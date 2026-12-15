set.seed(1234)

## a fit is permuted consistently: memberships, block proportions, connectivity, expectation
expect_permuted <- function(fit, before, o) {
  expect_equal(fit$memberships, match(before$memberships, o))
  expect_equal(fit$blockProp, before$blockProp[o])
  expect_equal(fit$connectParam$mean, before$connectParam$mean[o, o])
  expect_equal(fit$expectation, before$expectation)
  expect_equal(fit$ICL, before$ICL)
  expect_equal(fit$loglik, before$loglik)
}

test_that("SimpleSBM_fit: reorder with a custom order", {
  mySampler <- sampleSimpleSBM(90, c(.3, .3, .4),
                               list(mean = matrix(c(.8, .1, .3, .1, .6, .05, .3, .05, .4), 3, 3)))
  fit <- estimateSimpleSBM(mySampler$networkData, "bernoulli",
                           estimOptions = list(verbosity = 0, plot = FALSE, nbCores = 1))
  K <- fit$nbBlocks
  expect_gte(K, 2)
  before <- fit$clone(deep = TRUE)

  o <- c(K:1)
  expect_invisible(fit$reorder(o))
  expect_permuted(fit, before, o)

  ## back to the automatic order (decreasing connectivity) used after the estimation
  fit$reorder()
  expect_equal(fit$memberships, before$memberships)
  expect_equal(fit$connectParam$mean, before$connectParam$mean)

  ## wrong orders
  expect_error(fit$reorder(1:(K + 1)), "permutation")
  expect_error(fit$reorder(rep(1, K)), "permutation")
  expect_error(fit$reorder(c(K:2, 1.5)), "permutation")
  expect_error(fit$reorder(as.character(1:K)), "permutation")
})

test_that("SimpleSBM_fit: reorder with node covariates", {
  n <- 80
  Xnodes <- matrix(rnorm(n), n, 1)
  mySampler <- sampleSimpleSBM(n, c(.5, .5), list(mean = matrix(c(.8, .1, .1, .6), 2, 2)))
  fit <- estimateSimpleSBM(mySampler$networkData, "bernoulli", nodesCovariates = Xnodes,
                           estimOptions = list(verbosity = 0, plot = FALSE, nbCores = 1))
  skip_if(fit$nbBlocks < 2)
  K <- fit$nbBlocks
  before <- fit$clone(deep = TRUE)
  o <- c(K:1)
  fit$reorder(o)
  expect_equal(fit$memberships, match(before$memberships, o))
  expect_equal(fit$connectParam$mean, before$connectParam$mean[o, o])
  expect_equal(fit$expectation, before$expectation)
})

test_that("BipartiteSBM_fit: reorder with a custom order", {
  mySampler <- sampleBipartiteSBM(c(80, 100), list(row = c(.3, .3, .4), col = c(.5, .5)),
                                  list(mean = matrix(c(.9, .1, .5, .2, .7, .05), 3, 2)),
                                  dimLabels = c(row = "tree", col = "fungus"))
  fit <- estimateBipartiteSBM(mySampler$networkData, "bernoulli",
                              dimLabels = c(row = "tree", col = "fungus"),
                              estimOptions = list(verbosity = 0, plot = FALSE, nbCores = 1))
  K <- fit$nbBlocks
  expect_true(all(K >= 2))
  before <- fit$clone(deep = TRUE)
  oRow <- K[1]:1
  oCol <- K[2]:1

  ## named row/col
  expect_invisible(fit$reorder(list(row = oRow, col = oCol)))
  expect_equal(fit$memberships[[1]], match(before$memberships[[1]], oRow))
  expect_equal(fit$memberships[[2]], match(before$memberships[[2]], oCol))
  expect_equal(fit$blockProp[[1]], before$blockProp[[1]][oRow])
  expect_equal(fit$blockProp[[2]], before$blockProp[[2]][oCol])
  expect_equal(fit$connectParam$mean, before$connectParam$mean[oRow, oCol])
  expect_equal(fit$expectation, before$expectation)
  expect_equal(fit$ICL, before$ICL)

  ## named by the dimLabels, in any order; NULL keeps a dimension unchanged
  fit$reorder(list(fungus = oCol, tree = NULL))
  expect_equal(fit$memberships[[1]], match(before$memberships[[1]], oRow))
  expect_equal(fit$memberships[[2]], before$memberships[[2]])

  ## unnamed: rows first
  fit$reorder(list(oRow, NULL))
  expect_equal(fit$memberships, before$memberships)

  ## automatic order
  fit$reorder(list(oRow, oCol))
  fit$reorder()
  expect_equal(fit$memberships, before$memberships)
  expect_equal(fit$connectParam$mean, before$connectParam$mean)

  ## wrong orders
  expect_error(fit$reorder(oRow), "list of two")
  expect_error(fit$reorder(list(oRow)), "list of two")
  expect_error(fit$reorder(list(row = oRow, foo = oCol)), "names")
  expect_error(fit$reorder(list(row = oRow, row = oCol)), "names")
  expect_error(fit$reorder(list(row = oCol, col = oRow)), "permutation")
})
