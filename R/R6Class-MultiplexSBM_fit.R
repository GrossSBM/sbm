#' R6 Class definition of a Multiplex SBM fit
#'
#' This class is designed to give a representation and adjust a Multiplex SBM. The fit is performed by
#' \pkg{blockmodels} for dependent layers, and for independent layers when all of them are Bernoulli
#' with the same direction and without missing values; by \pkg{GREMLINS} otherwise.
#'
#' @import R6 GREMLINS
#' @export
MultiplexSBM_fit <-
  R6::R6Class(
    classname = "MultiplexSBM_fit",
    inherit = MultipartiteSBM_fit,
    # fields for internal use (referring to the mathematical notation)
    private = list(
      # connectivity of each layer (marginal connectivity in the dependent case)
      layerMeans = function() {
        if (!private$dependent) return(unname(map(self$connectParam, "mean")))
        if (self$modelName[1] == "bernoulli") {
          # connectParam$probXXX: probability of the combination XXX of values over the
          # layers, the k-th character being the value on the k-th layer. The marginal
          # connectivity of layer k sums the combinations with a 1 in position k.
          combis <- sub("^prob", "", names(self$connectParam))
          lapply(seq_len(self$nbNetworks), function(k)
            Reduce(`+`, self$connectParam[substr(combis, k, k) == "1"]))
        }
        else self$connectParam$mean
      },
      # blocks ordered by decreasing connectivity summed over the layers (marginal connectivities),
      # each layer weighted by the block proportions, as in the independent case (order_mbm)
      reorder_BM = function() {
        listPi <- if (is.list(private$pi)) private$pi else list(private$pi)
        o <- order_mbm(private$layerMeans(), listPi, private$arch)
        oRow <- o[[private$arch[1, 1]]]
        oCol <- o[[private$arch[1, 2]]]
        perm <- function(m) m[oRow, oCol, drop = FALSE]
        if (private$BMobject$model_name == "gaussian_multivariate") {
          private$theta$mean <- map(private$theta$mean, perm)
        } else {
          private$theta <- map(private$theta, perm)
        }
        private$Z  <- map2(private$Z, o, ~.x[, .y, drop = FALSE])
        private$pi <- if (is.list(private$pi)) map2(private$pi, o, ~.x[.y]) else private$pi[o[[1]]]
      },
      BMobject  = NULL,
      dependent = NULL,
      # independent layers fitted by blockmodels: all Bernoulli, all directed or all undirected, no NA
      # (missing values are only handled by GREMLINS)
      independentBM = function() {
        !private$dependent &&
          all(private$model == "bernoulli") &&
          (length(private$dimlab) == 2 || all(self$directed) || all(!self$directed)) &&
          !any(map_lgl(private$Y, ~anyNA(.x$networkData)))
      },
      # independent layers fitted by blockmodels: one connectivity matrix per layer, stored in each
      # network of the multiplex as for a GREMLINS fit
      import_from_BM_independent = function(index = which.max(private$BMobject$ICL)) {
        private$J    <- private$BMobject$PL[index]
        private$vICL <- private$BMobject$ICL[index]
        means <- private$BMobject$model_parameters[[index]]$pi
        m <- private$BMobject$memberships[[index]]
        Z <- if (length(private$dimlab) == 1) list(m$Z) else list(m$Z1, m$Z2)
        names(Z) <- private$dimlab
        pi <- lapply(Z, colMeans)
        o  <- order_mbm(means, pi, private$arch)
        Z  <- map2(Z, o, ~.x[, .y, drop = FALSE])
        pi <- map2(pi, o, ~.x[.y])
        oRow <- o[[private$arch[1, 1]]]
        oCol <- o[[private$arch[1, 2]]]
        for (s_ in seq_len(self$nbNetworks))
          private$Y[[s_]]$connectParam <- list(mean = means[[s_]][oRow, oCol, drop = FALSE])
        private$theta <- map(private$Y, "connectParam")
        lapply(private$Y, function(net) {
          if (inherits(net, "SimpleSBM_fit")) {
            net$probMemberships <- Z[[net$dimLabels]]
            net$blockProp       <- pi[[net$dimLabels]]
          } else {
            net$probMemberships <- unname(Z[net$dimLabels])
            net$blockProp       <- unname(pi[net$dimLabels])
          }
        })
        private$Z  <- Z
        private$pi <- pi
      },
      import_BM = function(index = which.max(private$BMobject$ICL)) {
        if (!private$dependent) private$import_from_BM_independent(index)
        else if (length(private$dimlab) == 1) private$import_from_BM_Simple(index)
        else private$import_from_BM_Bipartite(index)
      },
      names_layers_  = NULL,
      import_from_BM  = function(index = which.max(private$BMobject$ICL)) {
        private$J     <- private$BMobject$PL[index]
        private$vICL  <- private$BMobject$ICL[index]
        parameters    <- private$BMobject$model_parameters[[index]]
        private$theta <- switch(private$BMobject$model_name,
                "gaussian_multivariate" = list(mean=parameters$mu,cov=parameters$Sigma),
                # one matrix per combination of values over the layers: prob00, prob01, ...
                "bernoulli_multiplex"   = setNames(parameters$pi, paste0("prob", names(parameters$pi)))
        )},
      import_from_BM_Simple = function(index = which.max(private$BMobject$ICL)) { # a function updating the Class
        private$import_from_BM(index)
        listMemberships <- list(private$BMobject$memberships[[index]]$Z)
        names(listMemberships) <- self$dimLabels
        private$Z <- listMemberships
        private$pi  <- colMeans(private$Z[[1]])
        private$reorder_BM()
      },
      import_from_BM_Bipartite  = function(index = which.max(private$BMobject$ICL)) {
        private$import_from_BM(index)
        listMemberships <- list(
           private$BMobject$memberships[[index]]$Z1,
           private$BMobject$memberships[[index]]$Z2
        )
        names(listMemberships) <- self$dimLabels
        private$Z <- listMemberships
        private$pi  <- lapply(private$Z, colMeans)
        private$reorder_BM()
      }
    ),
    #-----------------------------------------------
    public = list(
      #' @description constructor for Multiplex SBM
      #' @param netList list of SBM object with
      #' @param dependentNet boolean indicating whether dependence is assumed between networks beyond the common dependence on the latent variables
      initialize = function(netList, dependentNet = FALSE) {

        # check whether the multipartite at hand is actually a multiplex
        lab_per_col <- map(netList, "dimLabels") %>%  reduce(rbind) %>% as.data.frame() %>% dplyr::summarize(across(everything(), ~length(unique(.x))))
        if (any(lab_per_col > 1))
          stop("list of networks provided does not correspond to a Multiplex architecture")
        super$initialize(netList)
        # CHECKING dependence structure


        if (dependentNet) {


          if (length(lab_per_col) == 1){
            if (! ( all(self$directed == TRUE) | all(self$directed == FALSE)) )
              stop("in the dependent case, all networks should be either directed or not directed")
          }

          dBern  <- all(self$modelName == "bernoulli")
          dGauss <- all(self$modelName == "gaussian")
          if (!(dGauss | dBern))
            stop("dependency in multiplex network is only handled when all layers are Gaussian or all layers are Bernoulli")
          if (dBern & self$nbNetworks > 10)
            warning("the dependent Bernoulli model has 2^nbLayers - 1 connectivity parameters per pair of blocks: with ",
                    self$nbNetworks, " layers the estimation may be very slow and memory-intensive")
        }
        private$dependent <- dependentNet
        # namesLayers
        private$names_layers_ <- names(netList)
      },
      #' @description estimation of the multiplex SBM, via blockmodels for dependent layers and for
      #'  independent Bernoulli layers (all directed or all undirected, without missing values), via GREMLINS otherwise
      #' @param estimOptions options for the estimation
      #' @details The list of parameters \code{estimOptions} essentially tunes the optimization process and the variational EM algorithm, with the following parameters
      #'  * "nbCores" integer for number of cores used.  Default is 2 (1 under Positron, which does not allow forking)
      #'  * "verbosity" integer for verbosity (0, 1). Default is 1
      #'  * "nbBlocksRange" List of length the number of functional groups, each element supplying the minimal and maximal number of blocks to be explored. The names of the list must be the names of the functional groups.  Default value is from 1 to 10)
      #'  * "initBM" Boolean. True if using simple and bipartite SBM as initialisations. Default value  = TRUE
      #'  * "maxiterVEM" Number of max. number of iterations in  the VEM. Default value  = 100
      #'  * "maxiterVE" Number of max. number of iterations in  the VE. Default value  = 100
      optimize = function(estimOptions) {

        if (!private$dependent && !private$independentBM()) {
          ## independent layers not all Bernoulli (Poisson, Gaussian, mixed models...),
          ## of different directions or with missing values: GREMLINS
          private$BMobject <- NULL
          super$optimize(estimOptions)
        } else {
          private$GREMLINSobject <- NULL
          currentOptions <- list(
            verbosity     = 3,
            plot          = private$dependent,
            explorFactor  = 1.5,
            nbBlocksRange = c(4,Inf),
            nbCores       = .default_nbCores(),
            fast          = TRUE
          )
          currentOptions[names(estimOptions)] <- estimOptions
          ## no plot when quiet, unless asked (as in estimate*SBM)
          if (isTRUE(estimOptions$verbosity == 0) && is.null(estimOptions$plot)) {currentOptions$plot <- FALSE}
          if (!private$dependent && !is.null(currentOptions$classifInit))
            warning("'classifInit' is only used by GREMLINS: it is ignored for independent Bernoulli layers, fitted by blockmodels")

          ## nbBlocksRange given for each functional group (as for GREMLINS):
          ## blockmodels explores the total number of blocks (sum over the rows and the columns)
          range <- currentOptions$nbBlocksRange
          if (is.list(range)) range <- c(sum(map_dbl(range, 1)), sum(map_dbl(range, 2)))

          ## Transform estimOptions to a suited for blockmodels list of options
          blockmodelsOptions <- list(
            verbosity          = currentOptions$verbosity,
            plotting           = if(currentOptions$plot) character(0) else "",
            explore_min        = unname(range[1]),
            explore_max        = unname(range[2]),
            ncores             = .check_nbCores(currentOptions$nbCores),
            exploration_factor = currentOptions$explorFactor
          )

          if (!private$dependent) {model_type="bernoulli_multiplex_independent"}
          else if (self$modelName[1]=="bernoulli") {model_type="bernoulli_multiplex"}
          else {model_type="gaussian_multivariate"}
          ## generating arguments for blockmodels call

          # membership type
          if (length(self$dimLabels)>1) {
            membership <-  "LBM" ; type="bipartite"
          } else {
            membership <- ifelse(!self$directed[1], "SBM_sym", "SBM") ; type="simple"
          }

          # recuperer les matrices
          ## missing values (NA) are handled by blockmodels for dependent layers: a dyad contributes
          ## through the marginal law of the layers observed on it (missing at random)
          Ys <- lapply(self$networkData, function(net) net$networkData)

          args <- list(membership_type =  membership, adj = Ys)
          args <- c(args, blockmodelsOptions)
          private$BMobject <- do.call(paste0("BM_", model_type), args)
          ## performing estimation
          private$BMobject$estimate()
          ## Exporting blockmodels output to the fields of the fit
          private$import_BM()

          invisible(private$BMobject)

        }
      },
      #' @description plot Multiplex Network
      #' @param type character for the type of plot: either 'data' (true connection), 'expected' (fitted connection) or 'graphon' (block connectivity of each layer on the unit square, blocks sized by the block proportions; the marginal connectivity of each layer in the dependent case) or 'parameters' (connectivity matrix of each layer as a heat map, block proportions as bars on the side). Default to 'data'.
      #' @param ordered TRUE is the matrices are plotted after reorganization with the blocks. Default value = TRUE
      #' @param plotOptions list of plot options for the matrix view
      plot = function(type = c('data','expected','graphon','parameters'), ordered = TRUE, plotOptions = list()){

        if (ordered) clustering <- self$memberships else clustering <- NULL

        switch(match.arg(type),
               "data" =
                 plotMultipartiteMatrix(
                   map(private$Y,"networkData"),
                   private$arch, private$dim, private$dimlab,private$names_layers_,
                   private$model, clustering, plotOptions,
                   # the background of the blocks is given by the (marginal) connectivity of each layer
                   blockMeans = fittedMeans(function() private$layerMeans(), length(private$Y))
                 ),
               "expected" ={
                  if (private$dependent==F) {expectations = self$predict()}
                 else {
                   expectations=self$predict()
                 }
                  plotMultipartiteMatrix(
                   expectations,
                   private$arch, private$dim, private$dimlab,private$names_layers_,
                   private$model, clustering,
                   modifyList(list(blockBackground = FALSE, graphonColors = TRUE), plotOptions)

                 )},
               "graphon" = {
                 means <- private$layerMeans()
                 # layers of different models are not on the same scale: each one is divided by its maximum
                 if (length(unique(private$model)) > 1) {means <- lapply(means, function(mu) mu / max(abs(mu)))}
                 names(means) <- if (is.null(private$names_layers_)) paste0("Layer", seq_along(means)) else private$names_layers_
                 blockProp <- if (length(private$dimlab) == 1) unlist(self$blockProp) else unname(self$blockProp)
                 plotGraphon(means, blockProp, self$nbNodes, private$dimlab, plotOptions)
               },
               "parameters" = {
                 # the values are those of each layer; with layers of different models, the colors
                 # of each layer are given by its connectivities divided by their maximum
                 means <- private$layerMeans()
                 names(means) <- if (is.null(private$names_layers_)) paste0("Layer", seq_along(means)) else private$names_layers_
                 blockProp <- if (length(private$dimlab) == 1) unlist(self$blockProp) else unname(self$blockProp)
                 plotParameters(means, blockProp, private$dimlab, plotOptions,
                                normalize = length(unique(private$model)) > 1)
               }
        )
      },
      #' @description show method
      #' @param type character used to specify the type of SBM
      show = function(type = "Fit of a Multiplex Stochastic Block Model"){
          cat(type, "\n")
          type <- ifelse(length(self$nbNodes==1),'Simple','Bipartite')
          cat(type, ' - ',self$nbNetworks, "layers networks", self$namesLayers ,'\n' )
          cat("nodesNames:",self$dimLabels,"\n")
          cat("=====================================================================\n")
          cat("nbNodes = (", self$nbNodes, ") --  nbBlocks  = (",self$nbBlocks, ")\n")
          cat("distributions on each network: ", self$modelName ,"\n")
          cat("Dependent networks:", self$dependentNetwork,"\n")
          cat("=====================================================================\n")
          cat("* Useful fields \n")
          cat("  $nbNetwork, $nbNodes, $nbBlocks, $dimLabels, $dependentNetwork \n")
          cat("  $modelName, $blockProp, $connectParam, $memberships, $networkData\n")
          cat("  $probMemberships, $loglik, $ICL, $storedModels, \n")
          cat("* R6 and S3 methods \n")
          cat("  plot, print, coef, predict, fitted, $setModel, $reorder \n")
        }

  ,
  #' @description prediction under the currently estimated model
  #' @return a list of matrices matrix of expected values for each dyad
  predict = function() {
    if (private$dependent) {
      warning("provided expectations are the marginal expectations in the dependent case")

      lmu <- private$layerMeans()
      if (length(self$dimLabels)==1)
      {Z <- self$probMemberships[[1]]
         pred <- lapply(lmu,function(mu){Z %*% mu %*% t(Z)})
      }
      else {
        Z1 <-  self$probMemberships[[1]]
        Z2 <-  self$probMemberships[[2]]
        pred <- lapply(lmu,function(mu){Z1 %*% mu %*% t(Z2)})
      }
    }
    else pred = map(private$Y, predict)
    pred },
  #' @description method to select a specific model among the ones fitted during the optimization.
  #'  Fields of the current MultiplexSBM_fit will be updated accordingly.
  #' @param index integer. When fitted by blockmodels (dependent layers, independent Bernoulli layers), the \code{indexModel} of the model in \code{storedModels}
  #'  (the number of blocks for simple networks, the sum of the numbers of row and column blocks for
  #'  bipartite networks). When fitted by GREMLINS, the index of the model (row number in storedModels).
  setModel = function(index) {
    if (is.null(private$BMobject)) return(super$setModel(index))
    if (!(index %in% self$storedModels$indexModel))
      stop("index must be one of the values of storedModels$indexModel: ",
           paste(sort(self$storedModels$indexModel), collapse = ", "))
    private$import_BM(index)
    invisible(self)
  }
  ),
  active = list(
    ### field with access only
    #' @field nbBlocks vector of size 2: number of blocks (rows, columns)
    nbBlocks    = function(value) {
      if(is.list(private$pi)){map_int(private$pi, length)}else{length(private$pi)}},
    #' @field dependentNetwork : connection parameters in each network
    dependentNetwork = function(value) {private$dependent},
    #' @field storedModels data.frame of all models fitted (and stored) during the optimization
    storedModels = function(value) {

      type <- ifelse(length(self$nbNodes)==1,'Simple','Bipartite')
      if (!is.null(private$BMobject)){

        nbConnectParam <- c(unlist(sapply(private$BMobject$model_parameters, function(param) param$n_parameters)))
        if(type == 'Simple'){
          nbBlocks <- unlist(sapply(private$BMobject$memberships, function(m) ncol(m$Z)))
          nbConnectParam <- unlist(sapply(private$BMobject$model_parameters, function(param) param$n_parameters))
          U <- data.frame(
            indexModel  = 1:length(nbBlocks),
            nbParams = nbConnectParam + nbBlocks - 1 -1 * (self$modelName[1]=='gaussian'),
            nbBlocks = nbBlocks,
            ICL      = private$BMobject$ICL,
            loglik   = private$BMobject$PL
          )
          }else{
            rowBlocks <- c(0, unlist(sapply(private$BMobject$memberships, function(m) ncol(m$Z1))))
            colBlocks <- c(0, unlist(sapply(private$BMobject$memberships, function(m) ncol(m$Z2))))
            nbConnectParam <- c(NA, unlist(sapply(private$BMobject$model_parameters, function(param) param$n_parameters)))
            U <- data.frame(
              indexModel = rowBlocks + colBlocks,
              nbParams  = nbConnectParam  + rowBlocks + colBlocks - 2  -1 * (self$modelName[1]=='gaussian'),
              rowBlocks = rowBlocks,
              colBlocks = colBlocks,
              nbBlocks  = rowBlocks + colBlocks,
              ICL       = private$BMobject$ICL,
              loglik    = private$BMobject$PL
            )
            U[!is.na(U$nbParams), , drop = FALSE]
        }
      }else{
        fit <- private$GREMLINSobject$fittedModel
        nbModels <- length(fit)
        if(type == 'Simple'){
          nbBlocks <- vapply(fit, function(m) m$paramEstim$v_K,1)
          }else{
          Blocks_ <- as.data.frame(t(sapply(fit, function(m) m$paramEstim$v_K)))
          rowBlocks  <- Blocks_[,1]
          colBlocks <- Blocks_[,2]
        }
        nbConnectParam <- sapply(fit, function(m){
          computeNbConnectParams_MBM(m$paramEstim$v_K, private$model, private$arch, private$directed_)
        })


        U <- switch(type,
                    Simple=
          data.frame(
          indexModel =  1:nbModels,
          nbParams  = nbConnectParam  +   nbBlocks-1,
          nbBlocks  = nbBlocks,
          ICL       = map_dbl(fit, "ICL"),
          loglik    = map_dbl(fit, ~last(.x$vJ))),
          Bipartite =
            data.frame(
            indexModel =  1:nbModels,
            nbParams  = nbConnectParam  +  rowBlocks +  colBlocks- 2 ,
            rowBlocks  = rowBlocks,
            colBlocks =  colBlocks,
            nbBlocks  = rowBlocks + colBlocks,
            ICL       = map_dbl(fit, "ICL"),
            loglik    = map_dbl(fit, ~last(.x$vJ)))
          )

      }

    U[order(U$ICL,decreasing = TRUE),]
    },
    #########
    #' @field namesLayers : names of the various Networks
    namesLayers    = function(value) {
      if (missing(value))
        return(private$names_layers_)
      else {
        stopifnot(length(value)==private$model)
        private$names_layers_ <- value
      }
    }
  )
)
