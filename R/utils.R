as_indicator <- function(clustering) {
  #K <- length(unique(clustering))
  K <- max(clustering)
  N  <- length(clustering)
  Z <- matrix(0, N, K)
  Z[cbind(seq.int(N), clustering)] <- 1
  Z
}

as_clustering <- function(indicator) {
  if (is.null(indicator)) {
    cl <- numeric(0)
  } else {
    if(is.matrix(indicator)){
      cl <- apply(indicator, 1, which.max)
    }
    if(is.vector(indicator)){
      cl <- indicator
    }
  }
  cl
}

##-------------------------------- Some utils function for math
.xlogx <- function(x) ifelse(x < .Machine$double.eps, 0, x*log(x))
.logistic <- function(x) {1/(1 + exp(-x))}
.logit    <- function(x) {log(x/(1 - x))}

## Expected network of a bernoulli SBM with covariates, under the block
## memberships (or their posterior probabilities) Z1 (rows) and Z2 (columns):
##   sum_{q,l} Z1[i,q] Z2[j,l] logistic(logit(mean[q,l]) + covarEffect[i,j])
## As logistic(logit(m) + b) = 1/(1 + (1-m)/m * exp(-b)), exp() is computed once per entry.
.bernoulli_covariates_expectation <- function(Z1, Z2, mean, covarEffect) {
  expB <- exp(-covarEffect)
  odds <- (1 - mean) / mean
  res  <- matrix(0, nrow(covarEffect), ncol(covarEffect))
  for (l in seq_len(ncol(Z2))) {
    A <- 0
    for (q in seq_len(ncol(Z1))) A <- A + Z1[, q] / (1 + odds[q, l] * expB)
    res <- res + A * rep(Z2[, l], each = nrow(covarEffect))
  }
  res
}

.softmax <- function(x) {
  if(!is.matrix(x)){x1 = matrix(x,nrow=1)}else{x1=x}
  x_shift <- x1 - apply(x1, 1, max)
  ex <- exp(x_shift)
  res <- ex / rowSums(ex)
  if(!is.matrix(x)){res = as.vector(res)}
  return(res)
}

## check that 'model' is a single character among the possible models
## (by default, the models for which the inference is implemented in estimateSimpleSBM / estimateBipartiteSBM)
.check_model <- function(model, possible_models = c('bernoulli', 'poisson', 'gaussian')) {
  if (!(is.character(model) && length(model) == 1 && model %in% possible_models))
    stop("The argument model must belong to: ", paste(possible_models, collapse = ", "), call. = FALSE)
}

.na2zero <- function(x) {
  x[is.na(x)] <- 0
  x
}

check_boundaries <- function(x, zero = .Machine$double.eps) {
  x[is.nan(x)] <- zero
  x[x > 1 - zero] <- 1 - zero
  x[x <     zero] <-     zero
  x
}

#----------------------- RE-ORDERING

order_mbm <- function(list_theta_mean,list_pi,E){

  nbFG <- length(list_pi)
  oAll <-lapply(1:nbFG,FUN = function(f_){
    V <- U <- rep(0,length(list_pi[[f_]]))
    wrow <- which(E[,1]==f_)
    if (length(wrow)>0){U <- c(rowSums(do.call('cbind',lapply(wrow,function(i){list_theta_mean[[i]]%*%list_pi[[E[i,2]]]}))))}
    wcol <- c(which( (E[,2]==f_) & E[,1] != E[,2] ))
    if (length(wcol)>0){V <- c(rowSums(do.call('cbind',lapply(wcol,function(i){c(list_pi[[E[i,1]]]%*% list_theta_mean[[i]])}))))}
    order(U+V,decreasing = TRUE)})
  oAll
}



#-------------------------- Nb of parameters in a MULTIPARTITE model
computeNbConnectParams_MBM <- function(nbBlocks,distrib,E,directed){
  DIR <- directed
  DIR[is.na(DIR)] = TRUE
  nb <- sapply(1:nrow(E),function(i){
    r <- nbBlocks[E[i,1]]*nbBlocks[E[i,2]]
    if (!DIR[i]){r <- r/2 + nbBlocks[E[i,1]]/2}
    if (distrib[i] == 'gaussian'){r <- r*2}
    if (distrib[i] == 'ZIgaussian'){r <- r*3}
    r}
  )
  sum(nb)
}



##-------------------------------- Parallel computing
## Positron forbids forking the R session (used by parallel::mclapply in blockmodels and GREMLINS)
.in_positron <- function() nzchar(Sys.getenv("POSITRON"))

.default_nbCores <- function() if (.in_positron()) 1 else 2

.check_nbCores <- function(nbCores) {
  if (.in_positron() && nbCores > 1) {
    warning("Positron does not allow forking the R session: 'nbCores' is set to 1.", call. = FALSE)
    nbCores <- 1
  }
  nbCores
}

##-------------------------------- Block order (reorder method of the fits)
## check that 'order' is a permutation of 1:nbBlocks and return it as integers
.check_block_order <- function(order, nbBlocks) {
  if (!is.numeric(order) || length(order) != nbBlocks || anyNA(order) ||
      !setequal(order, seq_len(nbBlocks)) || any(order != round(order)))
    stop("'order' must be a permutation of 1:", nbBlocks, " (the current block labels).", call. = FALSE)
  as.integer(order)
}
