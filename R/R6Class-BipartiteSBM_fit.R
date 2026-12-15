#' R6 Class definition of an Bipartite SBM fit
#'
#' This class is designed to give a representation and adjust an LBM fitted with blockmodels.
#'
#' @import R6 blockmodels
#' @export
BipartiteSBM_fit <-
  R6::R6Class(
    classname = "BipartiteSBM_fit",
    inherit = BipartiteSBM,
    private = list(
      J = NULL, # approximation of the log-likelihood
      vICL = NULL, # approximation of the ICL
      BMobject = NULL, # blockmodels output (used to stored the optimization results when blockmodels is used)
      import_from_BM = function(index = which.max(private$BMobject$ICL)) {
        private$J <- private$BMobject$PL[index]
        private$vICL <- private$BMobject$ICL[index]
        parameters <- private$BMobject$model_parameters[[index]]
        private$beta <- parameters$beta ## NULL if no covariates
        private$theta <- switch(private$BMobject$model_name,
          "bernoulli"                 = list(mean = parameters$pi),
          "bernoulli_covariates"      = list(mean = .logistic(parameters$m)),
          "bernoulli_covariates_fast" = list(mean = .logistic(parameters$m)),
          "poisson"                   = list(mean = parameters$lambda),
          "poisson_covariates"        = list(mean = parameters$lambda),
          "gaussian"                  = list(mean = parameters$mu, var = parameters$sigma2),
          "gaussian_covariates"       = list(mean = parameters$mu, var = parameters$sigma2),
          "ZIgaussian"                = list(mean = parameters$mu, var = parameters$sigma2, p0 = parameters$p0),
        )

        private$B <- vector('list',2)
        private$pi <- list(row = private$BMobject$memberships[[index]]$alpha1, col = private$BMobject$memberships[[index]]$alpha2)
        if (length(private$BMobject$memberships[[index]][["B"]]) > 0) {
          private[["B"]][[1]] <- private$BMobject$memberships[[index]][["B"]]
          if(self$nbNodesCovariates[1]==0){
            private[["B"]][[1]]=matrix(0,0,0)
            private$pi[[1]] = private$pi[[1]][1,]
            }
        }
        if (length(private$BMobject$memberships[[index]][["G"]]) > 0) {
          private[["B"]][[2]] <- private$BMobject$memberships[[index]][["G"]]
          if(self$nbNodesCovariates[2]==0){
            private[["B"]][[2]]=matrix(0,0,0)
            private$pi[[2]] = private$pi[[2]][1,]}
        }
        private$Z <- list(
          row = private$BMobject$memberships[[index]]$Z1,
          col = private$BMobject$memberships[[index]]$Z2
        )


      },
      permute_blocks = function(o) { # o: list of two permutations; the new row (col) block k is the former block o[[1]][k] (o[[2]][k])
        ## every block x block parameter (mean, and p0 in the ZI model); the scalar var is unchanged
        private$theta <- lapply(private$theta, function(theta) {
          if (is.matrix(theta)) theta[o[[1]], o[[2]], drop = FALSE] else theta
        })
        for (l in 1:2) {
          if (self$nbNodesCovariates[l] > 0 && self$nbBlocks[l] >= 2L && is.matrix(private$pi[[l]])) {
            private$pi[[l]] <- private$pi[[l]][, o[[l]], drop = FALSE]
          } else {
            private$pi[[l]] <- private$pi[[l]][o[[l]]]
          }
          private$Z[[l]] <- private$Z[[l]][, o[[l]], drop = FALSE]
          if (self$nbNodesCovariates[l] > 0 && self$nbBlocks[l] >= 2L) {
            private$B[[l]] <- private$B[[l]][, o[[l]], drop = FALSE]
            private$B[[l]] <- private$B[[l]] - private$B[[l]][, ncol(private$B[[l]])]
          }
        }
      }
    ),
    public = list(
      #' @description constructor for a Bipartite SBM fit
      #' @param incidenceMatrix rectangular (weighted) matrix
      #' @param model character (\code{'bernoulli'}, \code{'poisson'}, \code{'gaussian'})
      #' @param dimLabels labels of each dimension (in row, in columns)
      #' @param covarList an  optional list of covariates, each of whom must have the same dimension as \code{incidenceMatrix}
      #' @param nodesCovarList an  optional list of two matrices of covariates, each of whom must have the same dimension as \code{incidenceMatrix}
      initialize = function(incidenceMatrix, model, dimLabels = c(row = "row", col = "col"), covarList = list(), nodesCovarList = vector('list',2)) {
        ## SANITY CHECKS on data
        stopifnot(is.matrix(incidenceMatrix)) # must be a matrix
        stopifnot(all(sapply(covarList, nrow) == nrow(incidenceMatrix))) # consistency of the covariates
        stopifnot(all(sapply(covarList, ncol) == ncol(incidenceMatrix))) # with the network data
        stopifnot("Nodes covariates are either not provided or a list of one or two matrices named 'row' or 'col', with as many rows as there is row or col nodes." = (length(nodesCovarList) == 0 ||
        (length(nodesCovarList) == 2  &&
        ((length(nodesCovarList[[1]]) == 0 || is.matrix(nodesCovarList[[1]]) && nrow(nodesCovarList[[1]]) == nrow(incidenceMatrix)) &&
        (length(nodesCovarList[[2]]) == 0 || is.matrix(nodesCovarList[[2]]) && nrow(nodesCovarList[[2]]) == ncol(incidenceMatrix))))))



        isBinary <- all(.na2zero(incidenceMatrix) %in% c(0, 1))
        anyRealnumber <- any(.na2zero(incidenceMatrix)%%1!=0)

        if (isBinary & model %in% c("poisson", "gaussian")) warning("The network is binary: the bernoulli model is usually more appropriate than the ", model, " model.", call. = FALSE)
        if (!isBinary & model == "bernoulli") stop("The bernoulli model requires a binary network (0/1 entries).", call. = FALSE)
        if (anyRealnumber & model == "poisson") stop("The poisson model requires a network with integer entries.", call. = FALSE)



        ## INITIALIZE THE SBM OBJECT ACCORDING TO THE DATA
        connectParam <- switch(model,
          "bernoulli"  = list(mean = matrix(0, 0, 0)),
          "poisson"    = list(mean = matrix(0, 0, 0)),
          "gaussian"   = list(mean = matrix(0, 0, 0), var = 1),
          "ZIgaussian" = list(mean = matrix(0, 0, 0), var = 1, p0 = 0),
        )

        ## INITIALIZE THE SBM OBJECT ACCORDING TO THE DATA
        super$initialize(
          model = model,
          nbNodes = dim(incidenceMatrix),
          blockProp = rep(list(vector("numeric", 0)), 2),
          connectParam = connectParam,
          dimLabels = dimLabels,
          covarList = covarList,
          nodesCovarList = nodesCovarList
        )
        private$Y <- incidenceMatrix
      },
      #' @description function to perform optimization
      #' @param estimOptions a list of parameters controlling the inference algorithm and model selection. See details.
      #' @inherit estimateSimpleSBM details
      optimize = function(estimOptions = list()) {

        if (private$model == "ZIgaussian") stop("Inference not  yet  implemented for Bipartite ZI gaussian network")

        currentOptions <- list(
          verbosity = 3,
          plot = TRUE,
          exploreFactor = 1.5,
          exploreMin = 4,
          exploreMax = Inf,
          nbBlocksRange = c(4, Inf),
          explorationDirection = numeric(0),
          nbCores = .default_nbCores(),
          fast = TRUE,
          classifInit = NULL
        )
        currentOptions[names(estimOptions)] <- estimOptions
        ## no plot when quiet, unless asked (as in estimate*SBM)
        if (isTRUE(estimOptions$verbosity == 0) && is.null(estimOptions$plot)) {currentOptions$plot <- FALSE}

        ## Transform estimOptions to a suited for blockmodels list of options
        blockmodelsOptions <- list(
          verbosity          = currentOptions$verbosity,
          plotting           = if (currentOptions$plot) character(0) else "",
          explore_min        = currentOptions$exploreMin,
          explore_max        = currentOptions$exploreMax,
          ncores             = .check_nbCores(currentOptions$nbCores),
          exploration_factor = currentOptions$exploreFactor,
          exploration_direction = currentOptions$explorationDirection
        )
        fast <- currentOptions$fast

        ## generating arguments for blockmodels call

        args <- list(membership_type = "LBM", adj = private$Y)
        if (self$nbCovariates > 0) args$covariates <- private$X

        Xnodes <- private$Xnodes
        if (any(self$nbNodesCovariates > 0)){
          if (self$nbNodesCovariates[1]==0){Xnodes[[1]] <- matrix(1,private$dim[1],1)}
          if (self$nbNodesCovariates[2]==0){Xnodes[[2]] <- matrix(1,private$dim[2],1)}
          args$nodes_covariates <- Xnodes
        }


        args <- c(args, blockmodelsOptions)

        ## model construction

        model_type <- ifelse(self$nbCovariates > 0, paste0(private$model, "_covariates"), private$model)
        if (model_type == "bernoulli_covariates" & fast == TRUE) model_type <- "bernoulli_covariates_fast"
        private$BMobject <- do.call(paste0("BM_", model_type), args)

        ## performing estimation
        private$BMobject$estimate()

        ## additional initializations (k-means or clusterings supplied by the user)
        if (!is.null(currentOptions$classifInit))
          .classifInit_bipartite(currentOptions$classifInit, private$BMobject, private$Y)

        ## Exporting blockmodels output to BipartiteSBM_fit fields
        private$import_from_BM()

        invisible(private$BMobject)
      },
      #' @description method to select a specific model among the ones fitted during the optimization.
      #'  Fields of the current SBM_fit will be updated accordingly.
      #' @param index integer, the index of the model to be selected (row number in storedModels)
      setModel = function(index) {
        stopifnot(!is.null(private$BMobject))
        models <- self$storedModels
        stopifnot(index %in% seq.int(nrow(models)))
        private$import_from_BM(models$indexModel[index])
        self$reorder()
      },
      #' @description permute the block labels, in rows and in columns. By default, the blocks are sorted
      #'  by decreasing expected connectivity, as done automatically after the estimation. A custom order
      #'  can be given instead, for instance to ease the interpretation or the comparison of the plots.
      #' @param order \code{NULL} (default) to sort the blocks of both dimensions by decreasing expected connectivity,
      #'  or a list of two permutations, for the row blocks and the column blocks. The list can be named
      #'  \code{row}/\code{col} or by the \code{dimLabels}; otherwise the first element is for the rows.
      #'  \code{order$row[k]} is the current row block that becomes row block \code{k}. A \code{NULL} element
      #'  keeps the current order of this dimension. For instance, \code{order = list(row = c(1, 3, 2, 4), col = NULL)}
      #'  swaps row blocks 2 and 3 and leaves the column blocks unchanged.
      #' @return the fit itself, invisibly (the object is modified in place)
      reorder = function(order = NULL) {
        if (is.null(order)) {
          are_covariates <- sapply(1:2, function(l) (self$nbNodesCovariates[l] > 0 && self$nbBlocks[l] >= 2L && is.matrix(private$pi[[l]])))
          ## mean block proportions on each side
          pi_mean <- lapply(1:2, function(l) if (are_covariates[l]) colMeans(private$pi[[l]]) else private$pi[[l]])
          ## row blocks: mean connection to an average col node
          oRow <- order(private$theta$mean %*% pi_mean[[2]], decreasing = TRUE)
          ## col blocks: mean connection from an average row node
          oCol <- order(pi_mean[[1]] %*% private$theta$mean, decreasing = TRUE)
          o <- list(oRow, oCol)
        } else {
          if (!is.list(order) || length(order) != 2)
            stop("'order' must be NULL or a list of two permutations (row blocks, column blocks).", call. = FALSE)
          if (!is.null(names(order))) {
            dimNames <- list(c("row", unname(self$dimLabels[1])), c("col", unname(self$dimLabels[2])))
            side <- sapply(names(order), function(nm) which(sapply(dimNames, function(d) nm %in% d))[1])
            if (anyNA(side) || anyDuplicated(side))
              stop("The names of 'order' must be 'row' and 'col', or the dimLabels: ",
                   paste(self$dimLabels, collapse = ", "), ".", call. = FALSE)
            order <- order[order(side)]
          }
          o <- lapply(1:2, function(l) {
            if (is.null(order[[l]])) seq_len(self$nbBlocks[l]) else .check_block_order(order[[l]], self$nbBlocks[l])
          })
        }
        private$permute_blocks(o)
        invisible(self)
      },
      #' @description show method
      #' @param type character used to specify the type of SBM
      show = function(type = "Fit of a Bipartite Stochastic Block Model") {
        super$show(type)
        cat("* Additional fields\n")
        cat("  $probMemberships, $loglik, $ICL, $storedModels, \n")
        cat("* Additional methods \n")
        cat("  predict, fitted, $setModel, $reorder \n")
      }
    ),
    active = list(
      #' @field loglik double: approximation of the log-likelihood (variational lower bound) reached
      loglik = function(value) {
        private$J
      },
      #' @field ICL double: value of the integrated classification log-likelihood
      ICL = function(value) {
        private$vICL
      },
      #' @field penalty double, value of the penalty term in ICL
      penalty = function(value) {
        unname((self$nbConnectParam + self$nbCovariates) * log(self$nbDyads) + max(1,self$nbNodesCovariates[1])*(self$nbBlocks[1] - 1) * log(private$dim[1]) + max(1,self$nbNodesCovariates[2])*(self$nbBlocks[2] - 1) * log(private$dim[2]))
      },
      #' @field entropy double, value of the entropy due to the clustering distribution
      entropy = function(value) {
        -sum(.xlogx(private$Z[[1]])) - sum(.xlogx(private$Z[[2]]))
      },
      #' @field storedModels data.frame of all models fitted (and stored) during the optimization
      storedModels = function(value) {
        ## blockmodels stores the LBM models at index Q1 + Q2: index 1 is empty (NULL).
        ## We go through all the indices, with NA when no model is stored, so that
        ## indexModel is always the index of the model in blockmodels, used by
        ## import_from_BM(); setModel() takes a row number of this table
        BM  <- private$BMobject
        idx <- seq_along(BM$ICL)
        extract <- function(lst, f) vapply(idx, function(i) {
          if (i > length(lst) || is.null(lst[[i]])) NA_real_ else f(lst[[i]])
        }, numeric(1))
        rowBlocks      <- extract(BM$memberships,      function(m) ncol(m$Z1))
        colBlocks      <- extract(BM$memberships,      function(m) ncol(m$Z2))
        nbConnectParam <- extract(BM$model_parameters, function(param) param$n_parameters)
        U <- data.frame(
          indexModel = idx,
          nbParams = nbConnectParam + max(1,self$nbNodesCovariates[1])*(rowBlocks-1) + max(1,self$nbNodesCovariates[2])*(colBlocks - 1),
          rowBlocks = rowBlocks,
          colBlocks = colBlocks,
          nbBlocks = rowBlocks + colBlocks,
          ICL = c(BM$ICL),
          loglik = c(BM$PL)
        )
        U[!is.na(U$nbParams), , drop = FALSE]
      }
    )
  )
