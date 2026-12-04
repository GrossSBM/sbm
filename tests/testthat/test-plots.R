set.seed(1234)

## simple and bipartite samplers (they inherit the plot methods of SimpleSBM / BipartiteSBM)
simpleSampler <- sampleSimpleSBM(nbNodes = 40, blockProp = c(.4, .6),
                                 connectParam = list(mean = matrix(c(.8, .1, .1, .4), 2, 2)))
bipartiteSampler <- sampleBipartiteSBM(nbNodes = c(30, 50),
                                       blockProp = list(row = c(.5, .5), col = c(.2, .3, .5)),
                                       connectParam = list(mean = matrix(c(.9, .4, .1, .2, .6, .05), 2, 3, byrow = TRUE)))

test_that("matrix plots work for all types", {
  for (mySampler in list(simpleSampler, bipartiteSampler)) {
    for (type in c("data", "expected", "graphon", "parameters")) {
      expect_s3_class(plot(mySampler, type = type), "ggplot")
    }
    expect_s3_class(plot(mySampler, type = "data", ordered = FALSE), "ggplot")
    expect_s3_class(plot(mySampler, type = "data", plotOptions = list(blockBackground = FALSE)), "ggplot")
  }
})

test_that("the block background is drawn only with a clustering", {
  ## with a clustering, the background is a first layer of rectangles (GeomTile inherits from GeomRect)
  geoms <- function(g) unname(sapply(g$layers, function(l) class(l$geom)[1]))
  expect_true("GeomRect" %in% geoms(plot(simpleSampler, type = "data")))
  expect_false("GeomRect" %in% geoms(plot(simpleSampler, type = "data", ordered = FALSE)))
  expect_false("GeomRect" %in% geoms(plot(simpleSampler, type = "expected")))
})

test_that("the opacity of the blocks follows the connectivity of the model", {
  geoms <- function(g) unname(sapply(g$layers, function(l) class(l$geom)[1]))
  g <- plot(simpleSampler, type = "data")
  blocks <- g$layers[[which(geoms(g) == "GeomRect")]]$data
  mu <- simpleSampler$connectParam$mean
  expect_equal(blocks$value, mu[cbind(blocks$k, blocks$q)])
  expect_equal(order(blocks$alpha), order(blocks$value))
  ## same scale for several plots
  g <- plot(simpleSampler, type = "data", plotOptions = list(limits = c(0, 1)))
  blocks <- g$layers[[which(geoms(g) == "GeomRect")]]$data
  expect_equal(max(blocks$alpha), 0.04 + 0.71 * 0.8)
  ## labels of the blocks on the axes
  b <- ggplot2::ggplot_build(plot(bipartiteSampler, type = "data"))
  expect_equal(b$layout$panel_params[[1]]$x$get_labels(), c("c1", "c2", "c3"))
  expect_equal(b$layout$panel_params[[1]]$y$get_labels(), c("r1", "r2"))
})

test_that("the missing values are marked, except on the diagonal of simple networks", {
  geoms <- function(g) unname(sapply(g$layers, function(l) class(l$geom)[1]))
  Y <- simpleSampler$networkData
  diag(Y) <- NA
  Y[1, 2] <- Y[3, 4] <- NA
  g <- plotMyMatrix(Y, dimLabels = "node", clustering = list(row = simpleSampler$memberships))
  expect_equal(nrow(g$layers[[which(geoms(g) == "GeomPoint")]]$data), 2)
  expect_silent(ggplot2::ggplot_build(g))
  ## bipartite: all the missing values are marked
  B <- bipartiteSampler$networkData
  B[1:3, 1] <- NA
  g <- plotMyMatrix(B, dimLabels = c(row = "row", col = "col"))
  expect_equal(nrow(g$layers[[which(geoms(g) == "GeomPoint")]]$data), 3)
  ## no missing value: no cross
  expect_false("GeomPoint" %in% geoms(plot(bipartiteSampler, type = "data")))
})

test_that("plotMyGraphon works for simple and bipartite SBM", {
  g <- plotMyGraphon(simpleSampler$connectParam, simpleSampler$blockProp, simpleSampler$nbNodes, dimLabels = "node")
  expect_s3_class(g, "ggplot")
  ## one rectangle per pair of blocks
  expect_equal(nrow(g$data), 4)
  expect_equal(sort(g$data$value), sort(c(simpleSampler$connectParam$mean)))

  g <- plotMyGraphon(bipartiteSampler$connectParam$mean, bipartiteSampler$blockProp, bipartiteSampler$nbNodes,
                     dimLabels = c(row = "row", col = "col"), plotOptions = list(legend = TRUE, limits = c(0, 1)))
  expect_s3_class(g, "ggplot")
  expect_equal(nrow(g$data), 6)
  ## the blocks cover the whole network
  expect_equal(max(g$data$xmax), unname(bipartiteSampler$nbNodes[2]))
  expect_equal(min(g$data$ymin), -unname(bipartiteSampler$nbNodes[1]))
})

test_that("plotMyParameters works for simple and bipartite SBM", {
  geoms <- function(g) unname(sapply(g$layers, function(l) class(l$geom)[1]))
  g <- plotMyParameters(simpleSampler$connectParam, simpleSampler$blockProp, dimLabels = "node")
  expect_s3_class(g, "ggplot")
  ## one cell per pair of blocks, one bar per block on each side
  expect_equal(nrow(g$layers[[1]]$data), 4)
  expect_equal(sort(g$layers[[1]]$data$value), sort(c(simpleSampler$connectParam$mean)))
  expect_equal(nrow(g$layers[[which(geoms(g) == "GeomRect")]]$data), 4)

  g <- plot(bipartiteSampler, type = "parameters", plotOptions = list(legend = TRUE, values = FALSE, bar.labels = FALSE))
  expect_s3_class(g, "ggplot")
  expect_equal(nrow(g$layers[[1]]$data), 6)
  bars <- g$layers[[which(geoms(g) == "GeomRect")]]$data
  expect_equal(bars$p, unname(unlist(bipartiteSampler$blockProp)))
  expect_false("GeomText" %in% geoms(g))

  expect_error(plotMyParameters(matrix(.5, 2, 3), blockProp = list(c(.5, .5), c(.5, .5))), "do not match")

  ## multiplex: the layers side by side, the column bars repeated above each layer
  g <- plotMyParameters(list(a = matrix(c(.6, .1, .1, .3), 2, 2), b = matrix(c(.05, .2, .2, .01), 2, 2)),
                        blockProp = c(.4, .6), dimLabels = "country")
  expect_equal(nrow(g$layers[[1]]$data), 8)
  expect_equal(nrow(g$layers[[which(geoms(g) == "GeomRect")]]$data), 2 + 2 * 2)
  expect_true("b" %in% unlist(lapply(g$layers, function(l) l$data$label)))
  expect_error(plotMyParameters(list(matrix(.5, 2, 2), matrix(.5, 3, 3)), blockProp = c(.5, .5)), "do not match")
})

test_that("plotMyGraphon checks the dimensions", {
  expect_error(plotMyGraphon(matrix(.5, 2, 2), blockProp = c(.2, .3, .5)),
               "do not match")
  expect_error(plotMyGraphon(matrix(.5, 2, 3), blockProp = list(c(.5, .5), c(.5, .5))),
               "do not match")
})

test_that("the mesoscopic view of simple and bipartite SBM is a ggplot", {
  geoms <- function(g) unname(sapply(g$layers, function(l) class(l$geom)[1]))
  layerData <- function(g, geom) g$layers[[which(geoms(g) == geom)]]$data

  ## simple SBM: one loop per block, one edge per pair of blocks, one node per block
  g <- plot(simpleSampler, type = "meso", plotOptions = list(seed = 1))
  expect_s3_class(g, "ggplot")
  expect_equal(length(unique(layerData(g, "GeomPath")$id)), 2)
  expect_equal(nrow(layerData(g, "GeomSegment")), 1)
  expect_equal(layerData(g, "GeomText")$label, c("1", "2"))
  ## the area of the nodes is proportional to the block proportions
  r <- layerData(g, "GeomText")$r
  expect_equal(r^2 / sum(r^2), simpleSampler$blockProp)

  ## connectivity within the blocks as the color of the nodes: no loop
  g <- plot(simpleSampler, type = "meso", plotOptions = list(seed = 1, withinBlock = "fill"))
  expect_false("GeomPath" %in% geoms(g))

  ## the threshold removes the weak connections
  g <- plot(simpleSampler, type = "meso", plotOptions = list(seed = 1, edge.threshold = 0.2))
  expect_false("GeomSegment" %in% geoms(g))

  ## directed SBM: curved arrows in both directions
  directedSampler <- sampleSimpleSBM(nbNodes = 40, blockProp = c(.4, .6), directed = TRUE,
                                     connectParam = list(mean = matrix(c(.8, .1, .3, .4), 2, 2)))
  g <- plot(directedSampler, type = "meso", plotOptions = list(seed = 1))
  expect_equal(nrow(layerData(g, "GeomCurve")), 2)

  ## bipartite SBM: no loop, one edge per pair of row / column blocks, labels with prefixes
  g <- plot(bipartiteSampler, type = "meso")
  expect_s3_class(g, "ggplot")
  expect_false("GeomPath" %in% geoms(g))
  expect_equal(nrow(layerData(g, "GeomSegment")), 6)
  expect_equal(layerData(g, "GeomText")$label, c("r1", "r2", "c1", "c2", "c3"))
  g <- plot(bipartiteSampler, type = "meso", plotOptions = list(vertex.label.name = list(row = "A", col = "B")))
  expect_equal(layerData(g, "GeomText")$label, c("A1", "A2", "B1", "B2", "B3"))

  ## the coordinates of the blocks are returned, and can be given back modified
  g <- plot(simpleSampler, type = "meso", plotOptions = list(seed = 1))
  lay <- attr(g, "blockLayout")
  expect_equal(dim(lay), c(2, 2))
  expect_equal(rownames(lay), c("1", "2"))
  lay["1", ] <- c(-3, 0)
  g <- plot(simpleSampler, type = "meso", plotOptions = list(layout = lay))
  expect_equal(attr(g, "blockLayout"), lay)
  expect_silent(ggplot2::ggplot_build(g))
  expect_equal(unname(unlist(layerData(g, "GeomText")[1, c("x", "y")])), c(-3, 0))
})
