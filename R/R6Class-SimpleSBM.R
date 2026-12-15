#' R6 class for Simple SBM
#'
#' @export
SimpleSBM <-
  R6::R6Class(
    classname = "SimpleSBM",
    inherit = SBM,
    public = list(
      #' @description constructor for SBM
      #' @param model character describing the type of model
      #' @param nbNodes number of nodes in the network
      #' @param directed logical, directed network or not.
      #' @param blockProp parameters for block proportions (vector of list of vectors)
      #' @param connectParam list of parameters for connectivity with a matrix of means 'mean' and an optional scalar for the variance 'var'. The size of mu must match \code{blockProp} length
      #' @param dimLabels optional label for the node (default is "nodeName")
      #' @param covarParam optional vector of covariates effect
      #' @param covarList optional list of covariates data
      #' @param nodesCovarList optional list of one matrix with nodes covariates
      #' @param nodesCovarParam optional list of one matrix of parameters of effects of nodes covariates on clustering
      initialize = function(model, nbNodes, directed, blockProp, connectParam, dimLabels=c("node"), covarParam=numeric(length(covarList)), covarList=list(), nodesCovarList = list(node=matrix(0,0,0)), nodesCovarParam = list(node=matrix(0,0,0))) {

        ## SANITY CHECKS (on parameters)
        stopifnot(length(dimLabels) == 1)
        if (length(nodesCovarList[[1]]) == 0){
          stopifnot(is.atomic(blockProp))
          stopifnot(all(blockProp > 0), all(blockProp < 1)) # positive proportions
          stopifnot(all.equal(length(blockProp), ncol(connectParam$mean)),        # dimensions match between vector of
                  all.equal(length(blockProp), nrow(connectParam$mean)))        # block proportion and connectParam$mean
        }else{
          stopifnot(dim(nodesCovarList[[1]])[1]==nbNodes)
          #stopifnot(dim(nodesCovar)[2]==nrow(nodesCovarParam))
          #stopifnot(ncol(nodesCovarParam)==nrow(connectParam$mean))
        }



        ## Check that connectivity parameters and model are consistent
        switch(model,
          "bernoulli"  = stopifnot(all(connectParam$mean >= 0), all(connectParam$mean <= 1)),
          "poisson"    = stopifnot(all(connectParam$mean >= 0)),
          "gaussian"   = stopifnot(length(connectParam$var) == 1, connectParam$var > 0),
          "ZIgaussian" = stopifnot(all(connectParam$p0 >= 0), all(connectParam$p0 <= 1))
        )

        if (!directed) stopifnot(isSymmetric(connectParam$mean)) # connectivity and direction must agree
        super$initialize(model, directed, nbNodes, dimLabels, blockProp, connectParam, covarParam, covarList, nodesCovarList,nodesCovarParam=nodesCovarParam)
      },
      #' @description a method to sample new block memberships for the current SBM
      #' @param store should the sampled blocks be stored (and overwrite the existing data)? Default to FALSE
      #' @return the sampled blocks
      rMemberships = function(store = FALSE) {
        if (length(private$Xnodes[[1]])==0){
          Z <- t(rmultinom(private$dim, size = 1, prob = private$pi))
        }else{
          pZ <-  .softmax(private$Xnodes[[1]] %*% private$B[[1]])
          Z <- t(apply(pZ, 1, function(p) rmultinom(1, 1, prob = p)))
        }
        if (store) private$Z <- Z
        Z
      },
      #' @description a method to sample a network data (edges) for the current SBM
      #' @param store should the sampled edges be stored (and overwrite the existing data)? Default to FALSE
      #' @return the sampled network
      rEdges = function(store = FALSE) {
        Y <- suppressWarnings(private$sampling_func[[1]](self$nbNodes**2, list(mean = self$expectation, var = private$theta$var))) %>%
          matrix(private$dim, private$dim)
        diag(Y) <- NA
        if (!private$directed_) Y <- Y * lower.tri(Y) + t(Y * lower.tri(Y))
        if (store) private$Y <- Y
        Y
      },
      #--------------------------------------------
      #' @description prediction under the currently parameters
      #' @param covarList a list of covariates. By default, we use the covariates with which the model was estimated
      #' @param theta_p0 a threshold...
      #' @return a matrix of expected values for each dyad
      predict = function(covarList = self$covarList, theta_p0 = 0) {
        stopifnot(is.list(covarList), self$nbCovariates == length(covarList))

        mu <- ((1-theta_p0)>0.5 ) * private$theta$mean

        if (self$nbCovariates > 0) {
          stopifnot(all(sapply(covarList, nrow) == self$nbNodes,
                        sapply(covarList, ncol) == self$nbNodes))
          covarEffect <- roundProduct(covarList, private$beta)
          if (self$modelName == "bernoulli") {
            res <- .bernoulli_covariates_expectation(private$Z, private$Z, mu, covarEffect)
          } else {
            res <- private$invlink[[1L]](private$link[[1L]](private$Z %*% mu %*% t(private$Z)) + covarEffect)
          }
        } else {
          res <- private$Z %*% mu %*% t(private$Z)
        }
        rownames(res)<- rownames(private$Y)
        colnames(res)<- colnames(private$Y)
        res
      },
      #' @description show method
      #' @param type character used to specify the type of SBM
      show = function(type = "Simple Stochastic Block Model") {super$show(type)},
      #' @description basic matrix plot method for SimpleSBM object or mesoscopic plot
      #' @param type character for the type of plot: either 'data' (true connection), 'expected' (fitted connection), 'graphon' (block connectivity on the unit square, blocks sized by the block proportions), 'parameters' (connectivity matrix as a heat map, block proportions as bars on the side) or 'meso' (mesoscopic view). Default to 'data'.
      #' @param ordered logical: should the rows and columns be reordered according to the clustering? Default to \code{TRUE}.
      #' @param plotOptions list with the parameters for the plot. See help of the corresponding S3 method for details.
      #' @return a ggplot2 object
      #' @import ggplot2
      plot = function(type = c('data','expected','graphon','parameters','meso'), ordered = TRUE, plotOptions = list()) {

        if(is.null(self$memberships)) {ordered <- FALSE; type <- 'data'}
        if (ordered & !is.null(self$memberships))
          clustering <- list(row = self$memberships)
        else
          clustering <- NULL

        switch(match.arg(type),
          "meso" =
            plotMeso(
              piList     = list(private$pi),
              netList    = list(list(fg = c(1, 1), mean = private$theta$mean, directed = private$directed_)),
              nodeLabels = as.list(private$dimlab),
              plotOptions),
          "data" =
            plotMatrix(
              Mat         = self$networkData,
              dimLabels   = private$dimlab,
              clustering  = clustering,
              plotOptions = plotOptions,
              # the background of the blocks is given by their connectivity (without edge covariates)
              blockMeans  = if (self$nbCovariates == 0) private$theta$mean else NULL),
          "expected" =
            plotMatrix(
              Mat         = self$expectation,
              dimLabels   = private$dimlab,
              clustering  = clustering,
              plotOptions = modifyList(list(blockBackground = FALSE, graphonColors = TRUE), plotOptions)),
          "graphon" =
            plotGraphon(
              thetaMean   = self$connectParam$mean,
              pi          = self$blockProp,
              nbNodes     = self$nbNodes,
              dimLabels   = private$dimlab,
              plotOptions = plotOptions),
          "parameters" =
            plotParameters(
              thetaMean   = self$connectParam$mean,
              pi          = self$blockProp,
              dimLabels   = private$dimlab,
              plotOptions = plotOptions)
        )
      }
    ),
    active = list(
### field with write access
      #' @field dimLabels a single character giving the label of the nodes
      dimLabels    = function(value) {
        if (missing(value))
          return(private$dimlab)
        else {
          stopifnot(is.atomic(value), is.character(value), length(value) == 1)
          if (is.null(names(value))){names(value)  = c('node')}
          private$dimlab <- value
        }
      },
      #' @field blockProp vector of block proportions (aka prior probabilities of each block)
      blockProp   = function(value) {
        if (missing(value)){
          if(length(private$B[[1]])>0){
            return(colMeans(.softmax(private$Xnodes[[1]]%*%private$B[[1]])))
          }
          return(private$pi)
        }
        else {
          stopifnot(is.numeric(value), is.atomic(value),
                    all(value > 0), all(value < 1)) # positive proportions
          private$pi <- value
        }
      },
      #' @field connectParam parameters associated to the connectivity of the SBM, e.g. matrix of inter/inter block probabilities when model is Bernoulli
      connectParam   = function(value) {
        if (missing(value))
          return(private$theta)
        else {
          stopifnot(is.list(value))
          ## Check that connectivity parameters and model are consistent
          switch(private$model,
            "bernoulli"  = stopifnot(all(value$mean >= 0), all(value$mean <= 1)),
            "poisson"    = stopifnot(all(value$mean >= 0)),
            "gaussian"   = stopifnot(all(value$var > 0)),
            "ZIgaussian" = stopifnot(all(value$p0 >= 0), all(value$p0 <= 1))
          )
          if (!self$directed) stopifnot(isSymmetric(value$mean)) # connectivity and direction must agree
          private$theta <- value
        }
      },
      #' @field probMemberships  matrix of estimated probabilities for block memberships for all nodes
      probMemberships = function(value) {
        if (missing(value))
          return(private$Z)
        else {
          stopifnot(nrow(value) == private$dim)
          private$Z <- value
        }
      },
### field with access only
     #' @field mask Mask for the (potential) NAs in the adjacency matrix
     mask        = function(value) {
              mask <- (!is.na(private$Y)) * 1L
              diag(mask) <- 0
           return(mask)
      },
      #' @field nbBlocks number of blocks
      nbBlocks    = function(value) {
        if (!is.null(private$Z)) return(ncol(private$Z))
        ## no memberships yet (sampler): the dimension of the connectivity
        if (length(private$theta$mean) > 0) return(ncol(private$theta$mean))
        1
      },
      #' @field nbDyads number of dyads (potential edges in the network)
      nbDyads     = function(value) {
        if (is.null(private$Y)){
          ifelse(private$directed_, self$nbNodes*(private$dim - 1), private$dim*(private$dim - 1)/2)
        } else {
          ifelse(private$directed_, sum(self$mask), sum(self$mask)/2)
        }
        },
      #' @field nbConnectParam number of parameter used for the connectivity
      nbConnectParam = function(value) {ifelse(private$directed_, self$nbBlocks^2, self$nbBlocks*(self$nbBlocks + 1)/2)},
      #' @field nodesCovariates matrix of covariates on nodes
      nodesCovariates = function(value) {if (length(private$Xnodes[[1]])>0) private$Xnodes[[1]]},
      #' @field nodesCovariatesParam the matrix of  nodes covariates parameters
      nodesCovariatesParam = function(value) {if (length(private$Xnodes[[1]])>0) private$B[[1]]},
      #' @field nbNodesCovariates number of covariates on nodes
      nbNodesCovariates = function(value) {ifelse(length(private$Xnodes[[1]])>0,ncol(private$Xnodes[[1]]),0)},
      #' @field memberships vector of clustering
      memberships = function(value) {if (!is.null(private$Z)) as_clustering(private$Z)},
      #' @field indMemberships matrix for clustering memberships
      indMemberships = function(value) {as_indicator(as_clustering(private$Z))}
    )
  )

