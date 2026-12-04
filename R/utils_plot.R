#----------------------------------------------------------------------------------
myRepeat <- function(v,Qrow,Qcol){c(rep(v[1],Qrow),rep(v[2],Qcol))}
#----------------------------------------------------------------------------------
# Default colors of the plots: light grey panel, dark entries, orange blocks (the opacity growing
# with the connectivity), white lines between the blocks, grey crosses on the missing values
sbmPlotColors <- list(panel = "#F0F1F3", cell = "#2B2D42", block = "#FFA500", line = "white", missing = "grey55")
sbmAlphaRange <- c(0.04, 0.75)
#----------------------------------------------------------------------------------
# Opacity of the block colors, growing with the value from `blockAlpha.min` to `blockAlpha.max`.
# The values are rescaled between `limits` (by default [0, max] for non negative values, the range otherwise),
# after the transformation log(1 + x) if `logScale` (counts)
blockAlpha <- function(m, plotOptions, limits = NULL, logScale = FALSE){
  if (logScale) {
    m <- log1p(pmax(m, 0))
    if (!is.null(limits)) {limits <- log1p(pmax(limits, 0))}
  }
  if (is.null(limits)) {limits <- if (all(m >= 0, na.rm = TRUE)) c(0, max(m, na.rm = TRUE)) else range(m, na.rm = TRUE)}
  intensity <- (pmin(pmax(m, limits[1]), limits[2]) - limits[1]) / diff(limits)
  intensity[!is.finite(intensity)] <- 0
  plotOptions$blockAlpha.min + (plotOptions$blockAlpha.max - plotOptions$blockAlpha.min) * intensity
}
# color `col` with opacity `a`, flattened on white
blendWhite <- function(col, a){
  grDevices::rgb(t(255 - a * (255 - grDevices::col2rgb(col))), maxColorValue = 255)
}
#----------------------------------------------------------------------------------
# Options of the matrix plots (simple, bipartite, multiplex and multipartite networks)
matrixOptions <- function(){
  list(
    line.color = sbmPlotColors$line,
    line.width = NULL,
    legend = FALSE,
    legend.title = FALSE,
    legend.position = 'bottom',
    names.size = NULL,
    title = NULL,
    blockBackground = TRUE,
    graphonColors = FALSE,
    block.color = sbmPlotColors$block,
    blockAlpha.min = sbmAlphaRange[1],
    blockAlpha.max = sbmAlphaRange[2],
    blockScale = NULL,
    limits = NULL,
    blockLabels = TRUE,
    vertex.label.name = NULL,
    panel.color = sbmPlotColors$panel,
    cell.color = sbmPlotColors$cell,
    cell.size = NULL,
    missing.color = sbmPlotColors$missing
  )
}
# kind of the entries of a list of matrices: 'binary', 'counts' (non negative integers) or 'continuous'
valuesKind <- function(listMat){
  v <- unlist(listMat)
  v <- v[!is.na(v)]
  if (all(v %in% c(0, 1))) 'binary' else if (all(v >= 0 & v == round(v))) 'counts' else 'continuous'
}
# blocks of a sorted clustering: first and last positions, and labels
blockBounds <- function(cl){
  tab <- table(cl)
  end <- as.vector(cumsum(tab))
  list(start = c(1, head(end, -1) + 1), end = end, id = names(tab))
}
# one row per pair of blocks, with its value: the given connectivities (indexed by the labels of the
# blocks, as the memberships) or, without them, the mean of the observed entries of the block
blockValues <- function(Mat, bRow, bCol, values = NULL){
  b <- expand.grid(k = seq_along(bRow$end), q = seq_along(bCol$end))
  idRow <- suppressWarnings(as.integer(bRow$id))
  idCol <- suppressWarnings(as.integer(bCol$id))
  useValues <- !is.null(values) && !anyNA(c(idRow, idCol)) &&
    max(idRow) <= nrow(as.matrix(values)) && max(idCol) <= ncol(as.matrix(values))
  if (useValues) {
    b$value <- as.matrix(values)[cbind(idRow[b$k], idCol[b$q])]
  } else {
    b$value <- mapply(function(k, q) {
      mean(Mat[bRow$start[k]:bRow$end[k], bCol$start[q]:bCol$end[q]], na.rm = TRUE)
    }, b$k, b$q)
  }
  b
}
# Entries of the matrices (melted, with the columns names_col, names_row, link and miss):
# the links (binary), the non zero counts on a log scale, all the continuous values, or the colors
# of the graphon (graphonColors); the missing values are white with a cross
addCells <- function(g, melted, kind, currentOptions, nMax, legendName = 'Link'){
  size <- currentOptions$cell.size
  # small gaps between the links of small binary matrices
  if (is.null(size)) {size <- if (kind == 'binary' && !currentOptions$graphonColors && nMax <= 100) 0.88 else 1}
  obs <- melted[!is.na(melted$link), ]
  # links of the binary networks drawn with networks of counts or continuous values (multipartite)
  if (kind != 'binary' && !is.null(melted$binaryNet) && any(melted$binaryNet)) {
    links <- obs[obs$binaryNet & obs$link == 1, ]
    obs <- obs[!obs$binaryNet, ]
    g <- g + geom_tile(data = links, fill = currentOptions$cell.color,
                       width = if (is.null(currentOptions$cell.size)) 1 else currentOptions$cell.size,
                       height = if (is.null(currentOptions$cell.size)) 1 else currentOptions$cell.size)
  }
  if (currentOptions$graphonColors && kind != 'binary') {
    u <- range(obs$link)
    limits <- if (u[1] >= 0) c(0, u[2]) else u
    g <- g + geom_tile(data = obs, aes(fill = .data$link), width = 1, height = 1) +
      scale_fill_gradient(low  = blendWhite(currentOptions$block.color, currentOptions$blockAlpha.min),
                          high = blendWhite(currentOptions$block.color, currentOptions$blockAlpha.max),
                          limits = limits, name = legendName)
  } else if (kind == 'binary') {
    obs <- obs[obs$link == 1, ]
    g <- g + geom_tile(data = obs, aes(fill = 'link'), width = size, height = size) +
      scale_fill_manual(values = c(link = currentOptions$cell.color), name = NULL)
  } else if (kind == 'counts') {
    obs <- obs[obs$link > 0, ]
    g <- g + geom_tile(data = obs, aes(fill = .data$link), width = size, height = size) +
      scale_fill_gradient(low = 'grey75', high = currentOptions$cell.color, trans = 'log10', name = legendName)
  } else {
    g <- g + geom_tile(data = obs, aes(fill = .data$link), width = size, height = size) +
      scale_fill_gradient(low = 'grey92', high = currentOptions$cell.color, name = legendName)
  }
  miss <- melted[melted$miss, ]
  if (nrow(miss) > 0) {
    g <- g + geom_tile(data = miss, fill = 'white', width = size, height = size) +
      geom_point(data = miss, aes(colour = 'missing'), shape = 4, size = min(1.2, 40 / nMax), stroke = 0.4) +
      scale_colour_manual(values = c(missing = currentOptions$missing.color), name = NULL)
  }
  g
}
# connectivity matrices of the networks of a fit, NULL if not available (the network is not fitted)
fittedMeans <- function(getMeans, nbNet){
  means <- tryCatch(getMeans(), error = function(e) NULL)
  if (length(means) != nbNet || any(vapply(means, is.null, logical(1)))) NULL else means
}
# theme of the matrix plots
matrixTheme <- function(currentOptions){
  theme(axis.ticks = element_blank(), panel.grid = element_blank(),
        panel.background = element_rect(fill = currentOptions$panel.color, colour = NA),
        panel.border = element_blank(),
        axis.text = element_text(face = 'bold', colour = 'grey20'),
        plot.title = element_text(hjust = 0.5))
}
#----------------------------------------------------------------------------------
#' @importFrom rlang .data
#' @importFrom utils head modifyList
#' @importFrom prodlim row.match
#' @importFrom reshape2 melt
#----------------------------------------------------------------------------------
# Matrix of a simple or bipartite network, reordered by the clustering if any
#   blockMeans : connectivity of the blocks (fitted or simulated), giving the opacity of the background of
#                the blocks; NULL: the mean of the observed entries of each block
#----------------------------------------------------------------------------------
plotMatrix = function(Mat, dimLabels, clustering = NULL, plotOptions = list(), blockMeans = NULL){

  # `blockBackground` (default TRUE) adds a background to each block (row/col groups defined by
  # `clustering`), colored with `block.color`, its opacity growing with the connectivity of the block
  # from `blockAlpha.min` to `blockAlpha.max`. Without clustering, the blocks have no meaning and no
  # background is drawn.
  currentOptions <- c(matrixOptions(), list(rowNames = FALSE, colNames = FALSE))
  currentOptions[names(plotOptions)] <- plotOptions

  n1 <- dim(Mat)[1]
  n2 <- dim(Mat)[2]

  if (length(dimLabels) == 1){dimLabels = rep(dimLabels,2); names(dimLabels)  =c('row','col')}
  if (is.null(names(dimLabels))){names(dimLabels) = c('row','col')}
  # simple network: the diagonal (self-loops) is not part of the model, its missing values are not shown
  simple <- n1 == n2 && identical(unname(dimLabels[1]), unname(dimLabels[2]))

  if (is.null(rownames(Mat))){rownames(Mat) = as.factor(1:n1)}
  if (is.null(colnames(Mat))){colnames(Mat) = as.factor(1:n2)}
  if ((!currentOptions$rowNames)){rownames(Mat)= 1:n1}
  if ((!currentOptions$colNames)){colnames(Mat)= 1:n2}

  kind <- valuesKind(Mat)
  logScale <- if (is.null(currentOptions$blockScale)) kind == 'counts' else currentOptions$blockScale == 'log'
  missing <- is.na(Mat)
  if (simple) {diag(missing) <- FALSE}

  if (!is.null(clustering)) {
    clRow <- clustering$row
    clCol <- if (length(clustering) == 2) clustering$col else clustering$row
    oRow <- order(clRow)
    oCol <- order(clCol)
    Mat <- Mat[oRow, oCol, drop = FALSE]
    missing <- missing[oRow, oCol, drop = FALSE]
    bRow <- blockBounds(clRow[oRow])
    bCol <- blockBounds(clCol[oCol])
  }
  withBackground <- !is.null(clustering) && currentOptions$blockBackground
  if (withBackground) {
    blocks <- blockValues(Mat, bRow, bCol, blockMeans)
    # discrete axes: column j sits at x = j, row i at y = n1 - i + 1
    blocks$xmin <- bCol$start[blocks$q] - 0.5
    blocks$xmax <- bCol$end[blocks$q] + 0.5
    blocks$ymin <- n1 - bRow$end[blocks$k] + 0.5
    blocks$ymax <- n1 - bRow$start[blocks$k] + 1.5
    blocks$alpha <- blockAlpha(blocks$value, currentOptions, currentOptions$limits, logScale)
  }

  melted_Mat <- reshape2::melt(t(Mat))
  names(melted_Mat) <- c('names_col','names_row','link')
  melted_Mat$miss <- c(t(missing))
  if(is.numeric(melted_Mat$names_col)){melted_Mat$names_col <- as.character(melted_Mat$names_col)}
  if(is.numeric(melted_Mat$names_row)){melted_Mat$names_row <- as.character(melted_Mat$names_row)}
  melted_Mat$index_col = rep(1:n2,n1)
  melted_Mat$index_row = n1 - rep(1:n1,each = n2) + 1
  melted_Mat$names_col <- as.factor(melted_Mat$names_col)
  melted_Mat$names_col <- factor(melted_Mat$names_col, levels = melted_Mat$names_col[melted_Mat$index_row == 1])
  melted_Mat$names_row <- as.factor(melted_Mat$names_row)
  melted_Mat$names_row <- factor(melted_Mat$names_row, levels = melted_Mat$names_row[melted_Mat$index_col == 1][n1:1])

  # the first layer sets the discrete axes; the background of the blocks is drawn under the entries
  g <- ggplot(melted_Mat, aes(y = .data$names_row, x = .data$names_col)) + geom_blank()
  if (withBackground) {
    g <- g + geom_rect(data = blocks, inherit.aes = FALSE,
                       aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax, alpha = .data$alpha),
                       fill = currentOptions$block.color) +
      scale_alpha_identity()
  }
  g <- addCells(g, melted_Mat, kind, currentOptions, max(n1, n2))

  # axes: the names of the nodes, or the labels of the blocks at their centers
  xBreaks <- yBreaks <- NULL
  if (!is.null(clustering) && currentOptions$blockLabels) {
    prefix <- if (simple) rep(blockPrefixes(dimLabels[1], currentOptions$vertex.label.name), 2) else
      blockPrefixes(unname(dimLabels), currentOptions$vertex.label.name)
    if (!simple && is.null(currentOptions$vertex.label.name) && prefix[1] == prefix[2]) {prefix <- c('R', 'C')}
    if (!currentOptions$colNames) {
      xBreaks <- levels(melted_Mat$names_col)[floor((bCol$start + bCol$end) / 2)]
      xLabels <- paste0(prefix[2], bCol$id)
    }
    if (!currentOptions$rowNames) {
      yBreaks <- levels(melted_Mat$names_row)[n1 - floor((bRow$start + bRow$end) / 2) + 1]
      yLabels <- paste0(prefix[1], bRow$id)
    }
  }
  g <- g + if (is.null(xBreaks)) scale_x_discrete(drop = FALSE, expand = c(0, 0)) else
    scale_x_discrete(drop = FALSE, expand = c(0, 0), breaks = xBreaks, labels = xLabels)
  g <- g + if (is.null(yBreaks)) scale_y_discrete(drop = FALSE, expand = c(0, 0)) else
    scale_y_discrete(drop = FALSE, expand = c(0, 0), breaks = yBreaks, labels = yLabels)

  # size of the names: by default, small enough for the names not to overlap on a
  # 5 inches plot (rows and columns have the same width since aspect.ratio = n1/n2)
  names.size <- currentOptions$names.size
  if (is.null(names.size)) {names.size <- min(9, 250 / max(n1, n2))}
  g <- g + matrixTheme(currentOptions)
  if (currentOptions$colNames){
    # vertical names, ending at the axis and centered on their column
    g <- g + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = names.size, face = 'plain'))
  } else if (is.null(xBreaks)) {g <- g + theme(axis.text.x = element_blank())}
  if (currentOptions$rowNames){
    g <- g + theme(axis.text.y = element_text(size = names.size, face = 'plain'))
  } else if (is.null(yBreaks)) {g <- g + theme(axis.text.y = element_blank())}

  # the labels of the dimensions are the axis titles
  g <- g + labs(x = dimLabels[2], y = dimLabels[1]) + theme(aspect.ratio = n1/n2)
  if (!currentOptions$legend){g <- g +theme(legend.position = 'none')}else{
    g <- g +theme(legend.position = currentOptions$legend.position)
    if(!currentOptions$legend.title){g <- g+ theme(legend.title = element_blank())}}

  if (!is.null(clustering)) {
    lineWidth <- if (is.null(currentOptions$line.width)) 0.8 else currentOptions$line.width
    sepCol <- data.frame(sep = head(bCol$end, -1) + 0.5)
    sepRow <- data.frame(sep = n1 - head(bRow$end, -1) + 0.5)
    g <- g + geom_vline(data = sepCol, mapping = aes(xintercept = .data$sep), linewidth = lineWidth, col = currentOptions$line.color)
    g <- g + geom_hline(data = sepRow, mapping = aes(yintercept = .data$sep), linewidth = lineWidth, col = currentOptions$line.color)
  }
  if (!is.null(currentOptions$title)){g <- g + ggtitle(currentOptions$title) }
  g
}
##################################################################################
#----------------------------------------------------------------------------------
# Graphon of an SBM: the block connectivity drawn on the unit square, with blocks
# sized by the block proportions. The axes are in number of nodes, so that the aspect
# ratio of the plot reflects the dimensions of the network.
#----------------------------------------------------------------------------------
plotGraphon = function(thetaMean, pi, nbNodes, dimLabels, plotOptions = list()){

  currentOptions = list(
    line.color = sbmPlotColors$line,
    line.width = NULL,
    legend = FALSE,
    legend.title = FALSE,
    legend.position = 'bottom',
    title = NULL,
    block.color = sbmPlotColors$block,
    blockAlpha.min = sbmAlphaRange[1],
    blockAlpha.max = sbmAlphaRange[2],
    limits = NULL
  )
  currentOptions[names(plotOptions)] <- plotOptions

  if (!is.list(pi)) {pi <- list(pi, pi)}
  nbNodes <- rep_len(nbNodes, 2)
  dimLabels <- rep_len(dimLabels, 2)
  if (is.null(currentOptions$line.width)) {currentOptions$line.width = 0.8}

  # block 1 in the top left corner, as in plotMatrix
  endRow <- nbNodes[1] * cumsum(pi[[1]]); startRow <- c(0, head(endRow, -1))
  endCol <- nbNodes[2] * cumsum(pi[[2]]); startCol <- c(0, head(endCol, -1))
  # a list of connectivity matrices (multiplex networks) gives one panel per layer
  multiplex <- is.list(thetaMean)
  if (!multiplex) {thetaMean <- list(thetaMean)}
  if (is.null(names(thetaMean))) {names(thetaMean) <- paste0("Layer", seq_along(thetaMean))}
  blocks <- do.call(rbind, lapply(seq_along(thetaMean), function(l) {
    b <- expand.grid(k = seq_along(pi[[1]]), q = seq_along(pi[[2]]))
    b$value <- as.matrix(thetaMean[[l]])[cbind(b$k, b$q)]
    b$layer <- names(thetaMean)[l]
    b
  }))
  blocks$layer <- factor(blocks$layer, levels = names(thetaMean))
  blocks$xmin <- startCol[blocks$q]
  blocks$xmax <- endCol[blocks$q]
  blocks$ymin <- -endRow[blocks$k]
  blocks$ymax <- -startRow[blocks$k]

  limits <- currentOptions$limits
  if (is.null(limits)) {limits <- if (all(blocks$value >= 0)) c(0, max(blocks$value)) else range(blocks$value)}
  blocks$value <- pmin(pmax(blocks$value, limits[1]), limits[2])

  g <- ggplot(blocks) +
    geom_rect(aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax, fill = .data$value)) +
    scale_fill_gradient(low  = blendWhite(currentOptions$block.color, currentOptions$blockAlpha.min),
                        high = blendWhite(currentOptions$block.color, currentOptions$blockAlpha.max),
                        limits = limits) +
    geom_vline(xintercept = startCol[-1], linewidth = currentOptions$line.width, col = currentOptions$line.color) +
    geom_hline(yintercept = -startRow[-1], linewidth = currentOptions$line.width, col = currentOptions$line.color) +
    coord_fixed(expand = FALSE) +
    labs(x = dimLabels[2], y = dimLabels[1]) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(), panel.background = element_rect(fill = "white"),
          panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.3),
          plot.title = element_text(hjust = 0.5))
  if (multiplex) {
    # as the multiplex matrix plots: the layers on top, the nodes at the bottom and on the right
    g <- g + facet_wrap(~ layer) + scale_y_continuous(position = 'right') +
      theme(strip.background = element_blank(), strip.text = element_text(size = rel(1.1)))
  }

  if (!currentOptions$legend){g <- g + theme(legend.position = 'none')}else{
    g <- g + theme(legend.position = currentOptions$legend.position)
    if (!currentOptions$legend.title){g <- g + theme(legend.title = element_blank())}}
  if (!is.null(currentOptions$title)){g <- g + ggtitle(currentOptions$title)}
  g
}
##################################################################################
#----------------------------------------------------------------------------------
##################################################################################

plotMultipartiteMatrix = function(listMat, E, nbNodes, namesFG,namesLayers, distrib, clustering, plotOptions = list(), blockMeans = NULL) {

  #-------------------------------------------
  list_Mat <- listMat
  nbNet <- length(list_Mat)
  # missing values; the diagonal of the simple networks (self-loops) is not part of the model
  list_Miss <- lapply(1:nbNet, function(l) {
    m <- is.na(list_Mat[[l]])
    if (E[l, 1] == E[l, 2]) {diag(m) <- FALSE}
    m
  })
  # functional group (before the duplication of the multiplex columns) of each functional group
  origFG <- namesFG

  ###---------------------- check for multiplex
  wE <- which(duplicated(E) == FALSE)
  # for multiplex networks: name of the layer of each new column group, and names of the nodes in row and col
  layerLabels <- c(); multiplexTitles <- NULL
  if(length(wE) > 0){
    if (is.null(namesLayers)){namesLayers = paste("Layer", 1:nbNet, sep="")}
    for (i in wE){
      u.i <- rowSums(matrix(E[i,],nrow = nrow(E),2,byrow = T) == E)
      p.i <- which(u.i == 2)
      if(length(p.i) > 1){
      test_bipartite <- (E[p.i[1],1]!=E[p.i[1],2])
      FGi <- E[p.i[1],2]
      multiplexTitles <- c(row = unname(namesFG[E[p.i[1],1]]), col = unname(namesFG[FGi]))
      for (k in 1:length(p.i)){
        origFG <- c(origFG, origFG[FGi])
        namesFG <- c(namesFG,paste(namesFG[FGi],namesLayers[k],sep='. '))
        layerLabels[paste(namesFG[FGi],namesLayers[k],sep='. ')] <- namesLayers[k]
        nbNodes <- c(nbNodes,nbNodes[FGi])
        if (!is.null(clustering)){clustering[[length(clustering) + 1]] <- clustering[[FGi]]}
        if (!is.null(clustering)){names(clustering)<- namesFG}
        names(nbNodes) <- namesFG
        if(test_bipartite & (k==1)){E[p.i[k],2] <- max(E)}else{E[p.i[k],2] <- max(E)+1}
      }
      if(test_bipartite){
        origFG <- origFG[-FGi]
        namesFG <- namesFG[-FGi]
        nbNodes <- nbNodes[-FGi]
        if (!is.null(clustering)){
          rm_FGi <- c(1:(FGi-1),(FGi+1):length(clustering))
          clustering <- lapply(rm_FGi,function(l){clustering[[l]]})
          names(clustering) <- namesFG
        }
      }
    }
    }
    }

  nbFG <- length(unique(c(E)))





  #----------------------------------------
  # same block background and colors as plotMatrix (simple and bipartite SBM)
  currentOptions <- c(matrixOptions(), list(compact = TRUE, normalized = FALSE, nodeNames = FALSE))
  currentOptions[names(plotOptions)] = plotOptions
  normalized  <- currentOptions$normalized
  reordered <- !is.null(clustering)
  #----------------------------------------------

  if (reordered){
    if (!is.null(names(clustering))){clustering  <- lapply(1:nbFG,FUN  = function(i){clustering[[namesFG[i]]]})}
    nbBlocks <- sapply(clustering,function(s){length(unique(s))})
    list_Mat_reorder <- lapply(1:nbNet, function(l){
      clustering_row <- clustering[[E[l, 1]]]
      clustering_col <- clustering[[E[l, 2]]]
      oRow <- order(clustering_row)
      oCol <- order(clustering_col)
      list_Miss[[l]] <<- list_Miss[[l]][oRow, oCol, drop = FALSE]
      list_Mat[[l]][oRow, oCol, drop = FALSE]})
    clustering <- lapply(1:nbFG,FUN = function(i){sort(clustering[[i]])})
    list_Mat <- list_Mat_reorder
  }
  # kind of the entries of each network (before the normalization): the links of the binary networks
  # are drawn as such, the background of the blocks of networks of counts is on a log scale
  netKind <- vapply(list_Mat, valuesKind, character(1))
  if (normalized){
    list_Mat = lapply(1:nbNet,function(l){
      model <- distrib[l]
      mat  <- list_Mat[[l]]
      if (model == "poisson"){mat = mat/max(mat, na.rm = TRUE)}
      range_mat <- max(mat, na.rm = TRUE) - min(mat, na.rm = TRUE)
      if ( !(model %in% c("bernoulli","poisson"))){
        if (range_mat !=0){
          mat = (mat - min(mat, na.rm = TRUE))/(range_mat) + 0.1
        }
        else{if (min(mat, na.rm = TRUE)==0){
          mat = mat}
          else{
            mat = mat/mat}
        }
      }

      return(mat)
    }
    )
  }
  kind <- if (all(netKind == 'binary')) 'binary' else if (any(netKind == 'continuous') || normalized) 'continuous' else 'counts'
  logScale <- if (is.null(currentOptions$blockScale)) netKind == 'counts' else rep(currentOptions$blockScale == 'log', nbNet)
  ############## Optimize positions of matrices
  if (currentOptions$compact) {
    TranposColl <-
      lapply(
        0:(2 ^ nbNet / 2 - 1),
        FUN = function(x)
          head(as.integer(intToBits(x)), nbNet)
      )
    EColl <- lapply(
      1:(2 ^ nbNet / 2),
      FUN = function(i) {
        u <- which(TranposColl[[i]] == 1)
        Ex <- E
        if (length(u) > 0) {for (i in u) {Ex[i, 1:2] = E[i, 2:1]}}
        Ex
      }
    )
    GColl <- sapply(
      1:(2 ^ nbNet / 2),
      FUN = function(i) {
        G <- matrix(0, nbFG, nbFG)
        for (j in 1:nbNet) {G[EColl[[i]][j, 1], EColl[[i]][j, 2]] = 1}
        sum(rowSums(G) == 0) + sum(colSums(G) == 0)
      }
    )
    best <- which.max(GColl)
    E <- EColl[[best]]
    Tbest <- TranposColl[[best]]
    w = which(Tbest == 1)
    if (length(w) > 0) {
      for (i in w) {
        list_Mat[[i]] = t(list_Mat[[i]])
        list_Miss[[i]] = t(list_Miss[[i]])
        if (!is.null(blockMeans)) {blockMeans[[i]] <- t(blockMeans[[i]])}
      }
    }
  }
  ############################  meta matrix
  # network of matrices
  G <- matrix(0, nbFG, nbFG)
  for (i in 1:nbNet){G[E[i, 1], E[i, 2]] = 1}

  # places in metamatrix
  GRow <- as.numeric(rowSums(G)>=1)
  GCol <- as.numeric(colSums(G)>=1)
  EndFG_row <- cumsum(nbNodes * GRow)
  BegFG_row <- c(0, cumsum(nbNodes * GRow )[-nbFG]) + 1
  EndFG_col <- cumsum(nbNodes * GCol)
  BegFG_col <- c(0, cumsum(nbNodes * GCol )[-nbFG]) + 1


  n1 <- sum(nbNodes*GRow)
  n2 <- sum(nbNodes*GCol)
  MetaMat <- matrix(NA,n1 ,n2 )
  MetaMiss <- matrix(FALSE, n1, n2)
  MetaBinary <- matrix(FALSE, n1, n2)
  row_Names <- rep(NA,n1)
  col_Names <- rep(NA,n2)
  for (i in 1:nbFG) {
    for (j in 1:nbFG) {
      if (G[i, j] == 1) {
        place_row <-  BegFG_row[i]:EndFG_row[i]
        place_col <-  BegFG_col[j]:EndFG_col[j]
        kij <- which(rowSums(E == matrix(rep(c(i, j), nbNet),ncol = 2,nrow = nbNet, byrow = T )) == 2)
        net_ij <- list_Mat[[kij]]
        MetaMat[place_row, place_col] <- net_ij
        MetaMiss[place_row, place_col] <- list_Miss[[kij]]
        MetaBinary[place_row, place_col] <- netKind[kij] == 'binary'
        if(currentOptions$nodeNames){
          row_Names[place_row] <-rownames(net_ij)
          col_Names[place_col] <-colnames(net_ij)
        }
      }
    }
  }
  rownames(MetaMat) <- row_Names
  colnames(MetaMat) <- col_Names


  if(is.null(currentOptions$line.width)){currentOptions$line.width = 0.8}

  ############# background of each network (the panels without network stay empty), and of its
  ############# blocks, in the coordinates of each panel (as in plotMatrix)
  panels <- data.frame(FG_row = namesFG[E[, 1]], FG_col = namesFG[E[, 2]],
                       xmin = 0.5, xmax = sapply(list_Mat, ncol) + 0.5, ymin = 0.5, ymax = sapply(list_Mat, nrow) + 0.5)
  withBackground <- reordered && currentOptions$blockBackground
  if (withBackground) {
    blocks <- do.call(rbind, lapply(1:nbNet, function(l) {
      Mat <- list_Mat[[l]]
      n_l <- nrow(Mat)
      bRow <- blockBounds(clustering[[E[l, 1]]])
      bCol <- blockBounds(clustering[[E[l, 2]]])
      b <- blockValues(Mat, bRow, bCol, blockMeans[[l]])
      # the opacity is relative to each network (networks of different models)
      b$alpha <- blockAlpha(b$value, currentOptions, currentOptions$limits, logScale[l])
      b$xmin <- bCol$start[b$q] - 0.5
      b$xmax <- bCol$end[b$q] + 0.5
      b$ymin <- n_l - bRow$end[b$k] + 0.5
      b$ymax <- n_l - bRow$start[b$k] + 1.5
      b$FG_row <- namesFG[E[l, 1]]
      b$FG_col <- namesFG[E[l, 2]]
      b
    }))
  }
  FGCol <- rep(namesFG, times = nbNodes*GCol)
  FGRow <- rep(namesFG, times = nbNodes*GRow)

  ############# meltedMat
  melted_Mat = reshape2::melt(t(MetaMat))
  names(melted_Mat) <- c('names_col','names_row','link')
  melted_Mat$miss <- c(t(MetaMiss))
  melted_Mat$binaryNet <- c(t(MetaBinary))
  if (all(is.na(melted_Mat$names_col))){melted_Mat$names_col <- rep(1:n2,n1)}
  if (all(is.na(melted_Mat$names_row))){melted_Mat$names_row <- n1 - rep(1:n1,each = n2) + 1}

  if(is.numeric(melted_Mat$names_col)){melted_Mat$names_col <- as.character(melted_Mat$names_col)}
  if(is.numeric(melted_Mat$names_row)){melted_Mat$names_row <- as.character(melted_Mat$names_row)}

  melted_Mat$index_col = rep(1:n2,n1)
  melted_Mat$index_row = n1 - rep(1:n1,each = n2) + 1
  melted_Mat$names_col <- as.factor(melted_Mat$names_col)
  melted_Mat$names_col <- factor(melted_Mat$names_col, levels = melted_Mat$names_col[melted_Mat$index_row == 1])
  melted_Mat$names_row <- as.factor(melted_Mat$names_row)
  melted_Mat$names_row <- factor(melted_Mat$names_row, levels = melted_Mat$names_row[melted_Mat$index_col == 1][n1:1])
  # keep the order of the functional groups / layers (as.factor would sort them alphabetically,
  # and the panels would not be in the same order as in the other plots)
  melted_Mat$FG_row <- factor(rep(FGRow, each = n2), levels = unique(FGRow))
  melted_Mat$FG_col <- factor(rep(FGCol,  n1), levels = unique(FGCol))


  ############# PLOT

  # the first layer sets the discrete axes; the backgrounds are drawn under the entries
  # (same facet levels as melted_Mat: with character columns, ggplot2 sorts the panels alphabetically)
  facetLevels <- function(d) {
    d$FG_row <- factor(d$FG_row, levels = levels(melted_Mat$FG_row))
    d$FG_col <- factor(d$FG_col, levels = levels(melted_Mat$FG_col))
    d
  }
  g <- ggplot2::ggplot(melted_Mat, aes(y = .data$names_row, x = .data$names_col)) + geom_blank() +
    geom_rect(data = facetLevels(panels), inherit.aes = FALSE,
              aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
              fill = currentOptions$panel.color)
  if (withBackground) {
    g <- g + geom_rect(data = facetLevels(blocks), inherit.aes = FALSE,
                       aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax, alpha = .data$alpha),
                       fill = currentOptions$block.color) +
      scale_alpha_identity()
  }
  g <- addCells(g, melted_Mat, kind, currentOptions, max(nbNodes), ifelse(normalized, "Norm. Link", "Link"))
  g <- g +  labs(x = '', y = '')

  # axes: the labels of the blocks at their centers (the positions are global, each panel keeping its own)
  xBreaks <- yBreaks <- xLabels <- yLabels <- NULL
  if (reordered && currentOptions$blockLabels && !currentOptions$nodeNames) {
    prefixFG <- blockPrefixes(unique(origFG), currentOptions$vertex.label.name)
    prefixFG <- prefixFG[match(origFG, unique(origFG))]
    centers <- function(fg) {b <- blockBounds(clustering[[fg]]); list(pos = floor((b$start + b$end) / 2), label = paste0(prefixFG[fg], b$id))}
    for (fg in which(GCol == 1)) {
      cfg <- centers(fg)
      xBreaks <- c(xBreaks, levels(melted_Mat$names_col)[BegFG_col[fg] - 1 + cfg$pos])
      xLabels <- c(xLabels, cfg$label)
    }
    for (fg in which(GRow == 1)) {
      cfg <- centers(fg)
      yBreaks <- c(yBreaks, levels(melted_Mat$names_row)[n1 - (BegFG_row[fg] - 1 + cfg$pos) + 1])
      yLabels <- c(yLabels, cfg$label)
    }
  }
  yPosition <- if (is.null(multiplexTitles)) 'left' else 'right'
  g <- g + if (is.null(xBreaks)) scale_x_discrete(drop = TRUE, expand = c(0, 0)) else
    scale_x_discrete(drop = TRUE, expand = c(0, 0), breaks = xBreaks, labels = xLabels)
  g <- g + if (is.null(yBreaks)) scale_y_discrete(drop = TRUE, expand = c(0, 0), position = yPosition) else
    scale_y_discrete(drop = TRUE, expand = c(0, 0), position = yPosition, breaks = yBreaks, labels = yLabels)

  g <- g + matrixTheme(currentOptions) + theme(panel.background = element_blank())
  # size of the names: by default, small enough for the names not to overlap
  names.size <- currentOptions$names.size
  if (is.null(names.size)) {names.size <- min(9, 250 / max(n1, n2))}
  if (currentOptions$nodeNames){
    g <- g + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = names.size, face = 'plain'),
                   axis.text.y = element_text(size = names.size, face = 'plain'))
  } else {
    if (is.null(xBreaks)) {g <- g + theme(axis.text.x = element_blank())}
    if (is.null(yBreaks)) {g <- g + theme(axis.text.y = element_blank())}
  }

  if(!currentOptions$legend){
    g <- g + theme(legend.position = 'none')}
  else{
    g <- g +theme(legend.position = currentOptions$legend.position)
    if(!currentOptions$legend.title){g <- g+ theme(legend.title = element_blank())}
  }


  #g <- g + facet_grid(FG_row~ FG_col, scales = 'free')#coord_equal()
  if (is.null(multiplexTitles)) {
    # the functional groups are written as the axis titles of plotMatrix: columns at the bottom, rows on the left
    g <- g + facet_grid(FG_row~ FG_col, scales = 'free', space = 'free', switch = 'both')
    g <- g + theme(strip.background = element_blank(), strip.placement = 'outside',
                   strip.text = element_text(size = rel(1.1)), axis.title = element_blank())
  } else {
    # multiplex: the layers are written on top, the nodes at the bottom and on the right (as the graphon)
    g <- g + facet_grid(FG_row~ FG_col, scales = 'free', space = 'free',
                        labeller = labeller(FG_col = function(x) unname(layerLabels[x])))
    g <- g + labs(x = multiplexTitles[['col']], y = multiplexTitles[['row']])
    g <- g + theme(strip.background = element_blank(), strip.text.x = element_text(size = rel(1.1)),
                   strip.text.y = element_blank())
  }

  #g <- g + facet_grid(FG_row~ FG_col)



  ########## separators
  if (reordered){
    separate <- unlist(lapply(1:nbFG, function(l){
      sepColl <- cumsum(table(clustering[[l]]))
      #sepColl <- table(clustering[[l]])
      sepColl <- sepColl[-length(sepColl)]
      sepColl}))
    nbSep <- length(separate)
  }
  # no separator to draw when all the functional groups have a single block
  if (reordered && nbSep > 0) {
    separCol <- data.frame(sepCol = c(separate + 0.5),#+ rep(c(0,cumsum(GCol*nbNodes)[-nbFG]),nbBlocks-1) + 0.5),
                           FG_col = rep(namesFG,nbBlocks-1),
                           FG_col_index = rep(1:nbFG,nbBlocks-1))
    separCol <- do.call("rbind", replicate(nbFG^2,separCol ,simplify = FALSE))
    separCol$FG_row <- rep(namesFG,each = nbSep)
    separCol$FG_row_index <-  rep(1:nbFG,each = nbSep)
    testCol <- vapply(1:(nbSep*nbFG),function(i){1*(G[separCol$FG_row_index[i],separCol$FG_col_index[i]]==1)},1)
    separCol <- separCol[testCol==1,]

    separCol$nameSepCol = c()
    if(nrow(separCol)>1){
    for (i in 1:nrow(separCol)){
      separCol$nameSepCol[i] <- melted_Mat$names_col[melted_Mat$index_row==1][separCol$sepCol[i]]}
    }

    separRow <- data.frame(sepRow = 0.5 + rep(nbNodes*GRow,nbBlocks - 1) -(separate),
                           FG_row = rep(namesFG,nbBlocks-1),
                           FG_row_index = rep(1:nbFG,nbBlocks-1))
    separRow <- do.call("rbind", replicate( nbFG,separRow ,simplify = FALSE))
    separRow$FG_col <- rep(namesFG,each = nbSep)
    separRow$FG_col_index <- rep(1:nbFG,each = nbSep)
    testRow <- vapply(1:(nbSep*nbFG),function(i){1*(G[separRow$FG_row_index[i],separRow$FG_col_index[i]]==1)},1)
    separRow <- separRow[testRow==1,]

    # same facet levels as melted_Mat (see blocks above)
    separCol$FG_row <- factor(separCol$FG_row, levels = levels(melted_Mat$FG_row))
    separCol$FG_col <- factor(separCol$FG_col, levels = levels(melted_Mat$FG_col))
    separRow$FG_row <- factor(separRow$FG_row, levels = levels(melted_Mat$FG_row))
    separRow$FG_col <- factor(separRow$FG_col, levels = levels(melted_Mat$FG_col))
    g <- g + geom_vline(data= separCol, aes(xintercept =  .data$sepCol), linewidth = currentOptions$line.width, col=currentOptions$line.color)
    g <- g + geom_hline(data= separRow, aes(yintercept = .data$sepRow), linewidth = currentOptions$line.width, col=currentOptions$line.color)
  }

  if (!is.null(currentOptions$title)){g <- g + ggtitle(currentOptions$title) }

  g
}

# default colors of ggplot2 for n discrete values (hue palette)
ggplotColors <- function(n){
  grDevices::hcl(h = seq(15, 375, length.out = n + 1), l = 65, c = 100)[1:n]
}
# colors of the types of nodes in the mesoscopic view: hue palette without the reds, oranges and yellows,
# so that the nodes are not confused with the connectivities (drawn in orange by default)
mesoColors <- function(n){
  if (n == 1) return(grDevices::hcl(h = 200, l = 70, c = 45))
  grDevices::hcl(h = seq(180, 320, length.out = n), l = 70, c = 45)
}
#-----------------------------------------------------------------
# Mesoscopic view of a simple, bipartite or multipartite SBM: the graphon drawn as a network.
# Each block is a node whose area is proportional to the block proportion, colored according to
# its type of nodes (functional group). The connectivity between two blocks (and
# within a block, as a loop) is drawn as an edge whose width and color grow with the connectivity,
# with the same colors as the graphon, on a scale common to all the networks.
#   piList  : list of the block proportions, one element per functional group
#   netList : list of the networks, each one a list with fg (the two functional groups),
#             mean (the matrix of connectivities) and directed (logical, NA for bipartite)
#   defaultLayout : layout used when plotOptions$layout is NULL: 'groups' (one row of blocks per
#             type of nodes) or 'free' (blocks attracted by their connectivity, whatever their type)
#-----------------------------------------------------------------
#' @importFrom graphics plot
plotMeso <- function(piList, netList, nodeLabels, plotOptions, defaultLayout = 'groups'){

  nbFG <- length(piList)
  currentOptions <- list(
    seed = NULL,
    title = NULL,
    layout = NULL,
    vertex.color = mesoColors(nbFG),
    vertex.frame.color = NA,
    vertex.shape = 'circle',
    vertex.size = 1,
    vertex.label.name = NULL,
    vertex.label.color = 'black',
    vertex.label.size = 3.5,
    vertex.label.inside = 0.5,
    withinBlock = 'loop',
    edge.threshold = -Inf,
    edge.width = 1,
    edge.curved = 0.2,
    edge.arrow.size = 1,
    block.color = sbmPlotColors$block,
    blockAlpha.min = sbmAlphaRange[1],
    blockAlpha.max = sbmAlphaRange[2],
    limits = NULL
  )
  currentOptions[names(plotOptions)] <- plotOptions
  for (opt in c('vertex.color', 'vertex.frame.color', 'vertex.shape', 'vertex.size')) {
    currentOptions[[opt]] <- rep_len(currentOptions[[opt]], nbFG)
  }

  #------------------ blocks (nodes of the mesoscopic graph)
  nbBlocks <- lengths(piList)
  offset <- c(0, cumsum(nbBlocks))[1:nbFG]
  nodes <- data.frame(fg = rep(1:nbFG, nbBlocks), q = unlist(lapply(nbBlocks, seq_len)), pi = unlist(piList))
  Q <- nrow(nodes)

  vertex.label <- currentOptions$vertex.label.name
  if (is.null(vertex.label)) {
    if (nbFG > 1) {
      # shortest prefixes of the labels of the dimensions which distinguish them
      dimLab <- unlist(nodeLabels)
      i <- 1
      prefix <- substr(dimLab, 1, i)
      while (anyDuplicated(prefix) && i < max(nchar(dimLab))) {i <- i + 1; prefix <- substr(dimLab, 1, i)}
      nodes$label <- paste0(prefix[nodes$fg], nodes$q)
    } else {
      nodes$label <- as.character(nodes$q)
    }
  } else {
    # prefix of the labels, one by type of nodes (as in the previous versions)
    nodes$label <- paste0(rep_len(unlist(vertex.label), nbFG)[nodes$fg], nodes$q)
  }

  #------------------ connectivities (edges of the mesoscopic graph)
  edges <- do.call(rbind, lapply(netList, function(net) {
    i <- net$fg[1]; j <- net$fg[2]
    m <- matrix(net$mean, nbBlocks[i], nbBlocks[j])
    e <- expand.grid(q = 1:nbBlocks[i], l = 1:nbBlocks[j])
    directed <- isTRUE(net$directed)
    if (i == j && !directed) {e <- e[e$q <= e$l, ]}
    data.frame(from = offset[i] + e$q, to = offset[j] + e$l,
               value = m[cbind(e$q, e$l)], directed = directed)
  }))
  # same colors as the graphon, on a scale common to all the networks
  allValues <- unlist(lapply(netList, function(net) net$mean))
  limits <- currentOptions$limits
  if (is.null(limits)) {limits <- if (all(allValues >= 0)) c(0, max(allValues)) else range(allValues)}
  alpha <- blockAlpha(edges$value, currentOptions, limits)
  edges$intensity <- (alpha - currentOptions$blockAlpha.min) / (currentOptions$blockAlpha.max - currentOptions$blockAlpha.min)
  edges$color <- vapply(alpha, function(a) blendWhite(currentOptions$block.color, a), character(1))
  edges$width <- currentOptions$edge.width * (0.2 + 2.8 * edges$intensity)
  edges <- edges[edges$value >= currentOptions$edge.threshold, ]
  edges <- edges[order(edges$intensity), ]

  #------------------ layout
  layout <- currentOptions$layout
  if (is.null(layout)) {layout <- if (nbFG == 1) 'free' else defaultLayout}
  if (is.character(layout)) {
    layout <- match.arg(layout, c('groups', 'free'))
    if (layout == 'groups' && nbFG > 1) {
      layout <- mesoLayoutFG(t(sapply(netList, function(net) net$fg)), nbBlocks)
    } else {
      # blocks attracted by their connectivity (the seed is set before the random layout)
      if (!is.null(currentOptions$seed)) {set.seed(currentOptions$seed)}
      inter <- edges[edges$from != edges$to, ]
      g <- igraph::make_empty_graph(n = Q, directed = FALSE)
      g <- igraph::add_edges(g, rbind(inter$from, inter$to), weight = 0.01 + inter$intensity)
      layout <- if (Q == 1) matrix(0, 1, 2) else igraph::layout_with_fr(g, weights = igraph::E(g)$weight)
      # spread the blocks: the closest ones are at distance 1
      if (Q > 1) {layout <- layout / min(stats::dist(layout))}
    }
  }
  layout <- as.matrix(layout)
  nodes$x <- layout[, 1]
  nodes$y <- layout[, 2]

  # radius of the blocks: area proportional to the proportion, without overlap. The proportions
  # sum to 1 within each type of nodes: the largest block of each type has the maximal size
  dmin <- if (Q > 1) min(stats::dist(layout)) else 1
  piMax <- vapply(piList, max, numeric(1))[nodes$fg]
  nodes$r <- currentOptions$vertex.size[nodes$fg] * 0.4 * dmin * sqrt(nodes$pi / piMax)
  nodes$shape <- currentOptions$vertex.shape[nodes$fg]
  nodes$fill  <- currentOptions$vertex.color[nodes$fg]
  # simple SBM: the connectivity within the blocks can be given by the color of the nodes
  fillWithin <- nbFG == 1 && currentOptions$withinBlock == 'fill'
  if (fillWithin) {
    selfValue <- vapply(seq_len(Q), function(k) {
      v <- edges$value[edges$from == k & edges$to == k]
      if (length(v)) v else limits[1]}, numeric(1))
    nodes$fill <- vapply(blockAlpha(selfValue, currentOptions, limits),
                         function(a) blendWhite(currentOptions$block.color, a), character(1))
  }
  nodes$frame <- currentOptions$vertex.frame.color[nodes$fg]

  # free direction around each node: middle of the largest angular gap between the other blocks
  nodes$angle <- vapply(seq_len(Q), function(i) {
    others <- setdiff(seq_len(Q), i)
    if (length(others) == 0) return(base::pi / 2)
    angles <- sort(atan2(nodes$y[others] - nodes$y[i], nodes$x[others] - nodes$x[i]))
    gaps <- diff(c(angles, angles[1] + 2 * base::pi))
    angles[which.max(gaps)] + max(gaps) / 2
  }, numeric(1))

  # nodes as polygons (circles, squares, diamonds or triangles of the same area)
  polys <- do.call(rbind, lapply(seq_len(Q), function(k) {
    r <- nodes$r[k]
    xy <- switch(nodes$shape[k],
      square   = {h <- r * sqrt(base::pi) / 2; cbind(c(-h, h, h, -h), c(-h, -h, h, h))},
      diamond  = {h <- r * sqrt(base::pi / 2); cbind(c(0, h, 0, -h), c(-h, 0, h, 0))},
      triangle = {R <- r * sqrt(4 * base::pi / sqrt(27)); t <- base::pi / 2 + c(0, 2, 4) * base::pi / 3
                  cbind(R * cos(t), R * sin(t))},
      {t <- seq(0, 2 * base::pi, length.out = 61)[-61]; cbind(r * cos(t), r * sin(t))})
    data.frame(id = k, x = nodes$x[k] + xy[, 1], y = nodes$y[k] + xy[, 2])
  }))
  polys$fill  <- nodes$fill[polys$id]
  polys$frame <- nodes$frame[polys$id]

  #------------------ edges between blocks, from the border of the nodes
  inter <- edges[edges$from != edges$to, ]
  if (nrow(inter) > 0) {
    dx <- nodes$x[inter$to] - nodes$x[inter$from]
    dy <- nodes$y[inter$to] - nodes$y[inter$from]
    len <- sqrt(dx^2 + dy^2)
    # distance from the center to the border of the node, in the direction of the edge
    toBorder <- function(k) {
      ux <- abs(dx) / len; uy <- abs(dy) / len
      r <- nodes$r[k]
      ifelse(nodes$shape[k] == 'square', r * sqrt(base::pi) / 2 / pmax(ux, uy),
      ifelse(nodes$shape[k] == 'diamond', r * sqrt(base::pi / 2) / (ux + uy), r))
    }
    inter$x    <- nodes$x[inter$from] + dx / len * toBorder(inter$from)
    inter$y    <- nodes$y[inter$from] + dy / len * toBorder(inter$from)
    inter$xend <- nodes$x[inter$to]   - dx / len * toBorder(inter$to)
    inter$yend <- nodes$y[inter$to]   - dy / len * toBorder(inter$to)
    # undirected edges between aligned blocks would go through the blocks between them: curved
    inter$curved <- inter$directed | abs(dy) < 1e-8 * max(1, len)
  }
  # connectivity within a block: loop on the outer side of the node
  loops <- if (fillWithin) edges[0, ] else edges[edges$from == edges$to, ]
  loopPaths <- NULL
  if (nrow(loops) > 0) {
    loopPaths <- do.call(rbind, lapply(seq_len(nrow(loops)), function(k) {
      i <- loops$from[k]
      d <- c(cos(nodes$angle[i]), sin(nodes$angle[i]))
      rl <- 0.6 * nodes$r[i]
      cl <- c(nodes$x[i], nodes$y[i]) + d * (nodes$r[i] + 0.5 * rl)
      t <- seq(0, 2 * base::pi, length.out = 61)
      data.frame(id = k, x = cl[1] + rl * cos(t), y = cl[2] + rl * sin(t),
                 color = loops$color[k], width = loops$width[k])
    }))
  }

  #------------------ labels: inside the large blocks, outside the small ones (beyond their loop)
  # (minimal relative radius for a label of 2 characters, proportional to the number of characters)
  inside <- nodes$r >= pmin(1, currentOptions$vertex.label.inside * nchar(nodes$label) / 2) * max(nodes$r)
  hasLoop <- seq_len(Q) %in% loops$from
  ext <- nodes$r * ifelse(nodes$shape == 'circle', 1, 1.3) * ifelse(hasLoop, 1.9, 1) + 0.05 * dmin
  nodes$lx <- ifelse(inside, nodes$x, nodes$x + ext * cos(nodes$angle))
  nodes$ly <- ifelse(inside, nodes$y, nodes$y + ext * sin(nodes$angle))
  # text on the outer side of the anchor
  nodes$hjust <- ifelse(inside, 0.5, (1 - round(cos(nodes$angle), 10)) / 2)
  nodes$vjust <- ifelse(inside, 0.5, (1 - round(sin(nodes$angle), 10)) / 2)

  #------------------ plot
  g <- ggplot()
  if (!is.null(loopPaths)) {
    g <- g + geom_path(data = loopPaths, aes(x = .data$x, y = .data$y, group = .data$id,
                                              colour = .data$color, linewidth = .data$width),
                       lineend = 'round')
  }
  edgeAes <- aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
                 colour = .data$color, linewidth = .data$width)
  if (nrow(inter) > 0) {
    if (any(!inter$curved)) {
      g <- g + geom_segment(data = inter[!inter$curved, ], edgeAes)
    }
    if (any(inter$curved & inter$directed)) {
      g <- g + geom_curve(data = inter[inter$curved & inter$directed, ], edgeAes,
                          curvature = currentOptions$edge.curved,
                          arrow = arrow(length = unit(2.5 * currentOptions$edge.arrow.size, "mm"), type = "closed"))
    }
    if (any(inter$curved & !inter$directed)) {
      g <- g + geom_curve(data = inter[inter$curved & !inter$directed, ], edgeAes,
                          curvature = max(abs(currentOptions$edge.curved), 0.3))
    }
  }
  g <- g +
    geom_polygon(data = polys, aes(x = .data$x, y = .data$y, group = .data$id,
                                   fill = .data$fill, colour = .data$frame)) +
    geom_text(data = nodes, aes(x = .data$lx, y = .data$ly, label = .data$label,
                                hjust = .data$hjust, vjust = .data$vjust),
              colour = currentOptions$vertex.label.color, size = currentOptions$vertex.label.size) +
    scale_colour_identity() + scale_fill_identity() + scale_linewidth_identity() +
    coord_fixed() +
    theme_void() + theme(plot.title = element_text(hjust = 0.5))
  if (!is.null(currentOptions$title)) {g <- g + ggtitle(currentOptions$title)}
  # coordinates of the blocks, to be modified and given back in plotOptions$layout
  attr(g, 'blockLayout') <- matrix(c(nodes$x, nodes$y), Q, 2, dimnames = list(nodes$label, c('x', 'y')))
  g
}

#-----------------------------------------------------------------
# Layout of the blocks of several functional groups (FG): the blocks of each FG are aligned on a row,
# spaced by 1. The FG with the most connections (the hub) is in the middle; the FG connected to it are
# placed on the rows above or below it (balancing the number of blocks), the FG further away beyond
# them, on the same side. FG on the same row are placed side by side.
# For a bipartite SBM: the row blocks above, the column blocks below.
#   arch     : matrix with 2 columns, the pairs of FG connected by a network
#   nbBlocks : number of blocks of each FG
#-----------------------------------------------------------------
mesoLayoutFG <- function(arch, nbBlocks){

  nbFG <- length(nbBlocks)
  A <- matrix(FALSE, nbFG, nbFG)
  A[arch] <- TRUE
  A <- A | t(A)
  diag(A) <- FALSE
  hub <- which.max(rowSums(A))

  # breadth first search from the hub: level = distance to the hub, side = +1 (above) or -1 (below)
  level <- rep(NA, nbFG); side <- rep(0, nbFG)
  level[hub] <- 0
  blocksBySide <- c(0, 0) # above, below
  queue <- hub
  repeat {
    if (length(queue) == 0) {
      # FG not connected to the previous ones: start again from the first one
      if (all(!is.na(level))) break
      f <- which(is.na(level))[1]
      s <- if (blocksBySide[1] < blocksBySide[2]) 1 else -1
      level[f] <- max(level, na.rm = TRUE) + 1; side[f] <- s
      blocksBySide[(3 - s) / 2] <- blocksBySide[(3 - s) / 2] + nbBlocks[f]
      queue <- f
    }
    f <- queue[1]; queue <- queue[-1]
    for (g in which(A[f, ] & is.na(level))) {
      level[g] <- level[f] + 1
      side[g] <- if (f == hub) {if (blocksBySide[1] < blocksBySide[2]) 1 else -1} else side[f]
      blocksBySide[(3 - side[g]) / 2] <- blocksBySide[(3 - side[g]) / 2] + nbBlocks[g]
      queue <- c(queue, g)
    }
  }
  row <- side * level

  # blocks of the FG of each row side by side, the FG being separated by a gap of 1.5
  x <- vector('list', nbFG)
  for (r in unique(row)) {
    fgs <- which(row == r)
    starts <- cumsum(c(0, nbBlocks[fgs] + 0.5))[seq_along(fgs)]
    width <- starts[length(fgs)] + nbBlocks[fgs[length(fgs)]] - 1
    for (k in seq_along(fgs)) {x[[fgs[k]]] <- starts[k] + seq_len(nbBlocks[fgs[k]]) - 1 - width / 2}
  }
  maxQ <- max(tapply(nbBlocks, row, sum))
  gap <- max(1.5, 0.6 * maxQ)
  cbind(x = unlist(x), y = rep(row * gap, nbBlocks))
}
##################################################################################
#----------------------------------------------------------------------------------
# Parameters of an SBM: the connectivity matrices as heat maps (one cell per pair of
# blocks, colored as the graphon, with its value), the block proportions as bars: on the
# left for the row blocks, on top for the column blocks. All the elements are drawn in the
# same ggplot (unit cells, block 1 in the top left corner).
#
# plotParametersGrid draws a grid of heat maps: the row bands (types of nodes in row) are
# stacked vertically, the column bands side by side, each network being drawn at the
# crossing of its row band and its column band (as plotMultipartiteMatrix).
#   rowBands, colBands : lists of bands, each one a list with pi (block proportions), color
#             (of its bars), prefix (of the labels of its blocks) and title (NULL: no title)
#   nets    : list of networks, each one a list with row, col (indices of the bands) and mean
#             (matrix of connectivities)
#   axisTitles : titles of the axes (row, col), or NULL
#   normalize : the colors of each network are given by its connectivities divided by their
#             maximum (networks of different models), the values printed being unchanged
#----------------------------------------------------------------------------------
parametersOptions <- function(plotOptions, nbColors){
  currentOptions = list(
    legend = FALSE,
    legend.title = FALSE,
    legend.position = 'bottom',
    title = NULL,
    block.color = sbmPlotColors$block,
    blockAlpha.min = sbmAlphaRange[1],
    blockAlpha.max = sbmAlphaRange[2],
    limits = NULL,
    values = TRUE,
    values.digits = 2,
    values.size = 3.5,
    bar.color = mesoColors(nbColors),
    bar.size = 0.3,
    bar.max = NULL,
    bar.labels = TRUE,
    labels.size = 3,
    vertex.label.name = NULL
  )
  currentOptions[names(plotOptions)] <- plotOptions
  currentOptions
}
# prefixes of the labels of the blocks: as in the mesoscopic view, the shortest prefixes of the
# labels of the types of nodes which distinguish them ('' for a single type of nodes)
blockPrefixes <- function(dimLabels, vertex.label.name = NULL){
  if (!is.null(vertex.label.name)) return(rep_len(unlist(vertex.label.name), length(dimLabels)))
  if (length(unique(dimLabels)) == 1) return(rep('', length(dimLabels)))
  i <- 1
  prefix <- substr(dimLabels, 1, i)
  while (anyDuplicated(prefix) && i < max(nchar(dimLabels))) {i <- i + 1; prefix <- substr(dimLabels, 1, i)}
  if (anyDuplicated(prefix)) {prefix <- paste0('G', seq_along(dimLabels), '.')}
  prefix
}

plotParametersGrid = function(rowBands, colBands, nets, currentOptions, axisTitles = NULL, normalize = FALSE){

  K <- vapply(rowBands, function(b) length(b$pi), numeric(1))
  L <- vapply(colBands, function(b) length(b$pi), numeric(1))
  # position of the bands: separated by half a cell
  bandGap <- 0.5
  rowOffset <- c(0, cumsum(K + bandGap))[seq_along(K)]
  colOffset <- c(0, cumsum(L + bandGap))[seq_along(L)]
  H <- sum(K) + (length(K) - 1) * bandGap
  W <- sum(L) + (length(L) - 1) * bandGap

  # connectivity: one unit cell per pair of blocks
  cells <- do.call(rbind, lapply(seq_along(nets), function(m) {
    net <- nets[[m]]
    mu <- as.matrix(net$mean)
    b <- expand.grid(k = seq_len(K[net$row]), q = seq_len(L[net$col]))
    b$value <- mu[cbind(b$k, b$q)]
    b$fillValue <- if (normalize) b$value / max(abs(mu), na.rm = TRUE) else b$value
    b$x <- colOffset[net$col] + b$q - 0.5
    b$y <- -(rowOffset[net$row] + b$k - 0.5)
    b$net <- m
    b
  }))
  limits <- currentOptions$limits
  if (is.null(limits)) {limits <- if (all(cells$fillValue >= 0, na.rm = TRUE)) c(0, max(cells$fillValue, na.rm = TRUE)) else range(cells$fillValue, na.rm = TRUE)}
  cells$fillValue <- pmin(pmax(cells$fillValue, limits[1]), limits[2])

  # bars: their maximal length is a fraction `bar.size` of the largest band
  n <- max(K, L, 2)
  barLength <- currentOptions$bar.size * n
  barMax <- currentOptions$bar.max
  if (is.null(barMax)) {barMax <- max(unlist(lapply(c(rowBands, colBands), function(b) b$pi)))}
  gap <- 0.1
  bars <- rbind(
    do.call(rbind, lapply(seq_along(rowBands), function(r) {
      p <- rowBands[[r]]$pi
      data.frame(side = 'row', p = p, fill = rowBands[[r]]$color,
                 xmin = -gap - barLength * p / barMax, xmax = -gap,
                 ymin = -rowOffset[r] - seq_along(p) + 0.1, ymax = -rowOffset[r] - seq_along(p) + 0.9)})),
    do.call(rbind, lapply(seq_along(colBands), function(c) {
      p <- colBands[[c]]$pi
      data.frame(side = 'col', p = p, fill = colBands[[c]]$color,
                 xmin = colOffset[c] + seq_along(p) - 0.9, xmax = colOffset[c] + seq_along(p) - 0.1,
                 ymin = gap, ymax = gap + barLength * p / barMax)})))
  pct <- round(100 * bars$p)
  bars$label <- ifelse(pct == 0 & bars$p > 0, '<1%', paste0(pct, '%'))

  # room for the labels of the bars and for the titles of the bands
  # (the bars of one side may be shorter than barLength, when the largest proportion is on the other side)
  xLeft <- min(bars$xmin[bars$side == 'row']) - (if (currentOptions$bar.labels) 0.08 * n + 0.3 else 0.05 * n)
  yTop  <- max(bars$ymax[bars$side == 'col']) + (if (currentOptions$bar.labels) 0.03 * n + 0.2 else 0.05 * n)
  titleRoom <- 0.05 * n + 0.4
  colTitles <- rowTitles <- NULL
  if (any(!vapply(colBands, function(b) is.null(b$title), logical(1)))) {
    colTitles <- data.frame(x = colOffset + L / 2, y = yTop,
                            label = vapply(colBands, function(b) if (is.null(b$title)) '' else b$title, character(1)))
    yTop <- yTop + titleRoom
  }
  if (any(!vapply(rowBands, function(b) is.null(b$title), logical(1)))) {
    rowTitles <- data.frame(x = xLeft, y = -(rowOffset + K / 2),
                            label = vapply(rowBands, function(b) if (is.null(b$title)) '' else b$title, character(1)))
    xLeft <- xLeft - titleRoom
  }

  g <- ggplot() +
    geom_tile(data = cells, aes(x = .data$x, y = .data$y, fill = .data$fillValue),
              width = 1, height = 1, colour = 'white', linewidth = 1) +
    scale_fill_gradient(low  = blendWhite(currentOptions$block.color, currentOptions$blockAlpha.min),
                        high = blendWhite(currentOptions$block.color, currentOptions$blockAlpha.max),
                        limits = limits) +
    geom_rect(data = bars, aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
              fill = bars$fill)
  if (currentOptions$values) {
    g <- g + geom_text(data = cells, aes(x = .data$x, y = .data$y,
                                         label = formatC(.data$value, format = 'f', digits = currentOptions$values.digits)),
                       size = currentOptions$values.size)
  }
  if (currentOptions$bar.labels) {
    g <- g +
      geom_text(data = bars[bars$side == 'row', ], aes(x = .data$xmin - 0.05, y = (.data$ymin + .data$ymax) / 2, label = .data$label),
                hjust = 1, size = currentOptions$labels.size) +
      geom_text(data = bars[bars$side == 'col', ], aes(x = (.data$xmin + .data$xmax) / 2, y = .data$ymax + 0.05, label = .data$label),
                vjust = 0, size = currentOptions$labels.size)
  }
  # titles of the bands: as the strips of the multiplex graphon
  if (!is.null(colTitles)) {
    g <- g + geom_text(data = colTitles, aes(x = .data$x, y = .data$y, label = .data$label), vjust = 0, size = 4.3)
  }
  if (!is.null(rowTitles)) {
    g <- g + geom_text(data = rowTitles, aes(x = .data$x, y = .data$y, label = .data$label), vjust = 0, angle = 90, size = 4.3)
  }

  # labels of the blocks on the axes, colored as their bars when all the bands of an axis have the same color
  axisColor <- function(bands) {cols <- unique(vapply(bands, function(b) b$color, character(1))); if (length(cols) == 1) cols else 'grey20'}
  g <- g +
    scale_x_continuous(breaks = unlist(lapply(seq_along(colBands), function(c) colOffset[c] + seq_len(L[c]) - 0.5)),
                       labels = unlist(lapply(colBands, function(b) paste0(b$prefix, seq_along(b$pi)))), expand = c(0, 0)) +
    scale_y_continuous(breaks = unlist(lapply(seq_along(rowBands), function(r) -(rowOffset[r] + seq_len(K[r]) - 0.5))),
                       labels = unlist(lapply(rowBands, function(b) paste0(b$prefix, seq_along(b$pi)))), expand = c(0, 0),
                       position = 'right') +
    coord_fixed(xlim = c(xLeft, W), ylim = c(-H, yTop), clip = 'off') +
    theme(axis.ticks = element_blank(),
          axis.text.x = element_text(colour = axisColor(colBands), face = 'bold'),
          axis.text.y = element_text(colour = axisColor(rowBands), face = 'bold'),
          panel.grid = element_blank(), panel.background = element_rect(fill = 'white'),
          panel.border = element_blank(), axis.line = element_blank(),
          plot.title = element_text(hjust = 0.5))
  if (is.null(axisTitles)) {
    g <- g + labs(x = NULL, y = NULL)
  } else {
    # axis titles centered on the matrices, not on the whole panel (the y title is rotated by -90 degrees)
    g <- g + labs(x = axisTitles[2], y = axisTitles[1]) +
      theme(axis.title.x = element_text(hjust = (W / 2 - xLeft) / (W - xLeft)),
            axis.title.y.right = element_text(hjust = 1 - (H / 2) / (H + yTop)))
  }

  if (!currentOptions$legend){g <- g + theme(legend.position = 'none')}else{
    g <- g + theme(legend.position = currentOptions$legend.position)
    if (!currentOptions$legend.title){g <- g + theme(legend.title = element_blank())}}
  if (!is.null(currentOptions$title)){g <- g + ggtitle(currentOptions$title)}
  g
}

#----------------------------------------------------------------------------------
# Simple, bipartite and multiplex SBM
#   thetaMean : a matrix of connectivities, or a named list of matrices (multiplex SBM):
#               the layers are drawn side by side, each one with its column bars on top,
#               the row bars being drawn once on the left
#   pi        : a vector of block proportions (simple), a list of two vectors (bipartite)
#----------------------------------------------------------------------------------
plotParameters = function(thetaMean, pi, dimLabels, plotOptions = list(), normalize = FALSE){

  bipartite <- is.list(pi)
  if (!bipartite) {pi <- list(pi, pi)}
  dimLabels <- rep_len(dimLabels, 2)
  currentOptions <- parametersOptions(plotOptions, if (bipartite) 2 else 1)
  barColor <- rep_len(currentOptions$bar.color, 2)
  prefix <- if (bipartite) blockPrefixes(unname(dimLabels), currentOptions$vertex.label.name) else rep_len(blockPrefixes(dimLabels[1], currentOptions$vertex.label.name), 2)
  if (bipartite && is.null(currentOptions$vertex.label.name) && prefix[1] == prefix[2]) {prefix <- c('R', 'C')}

  multiplex <- is.list(thetaMean)
  if (!multiplex) {thetaMean <- list(thetaMean)}
  if (is.null(names(thetaMean))) {names(thetaMean) <- paste0("Layer", seq_along(thetaMean))}

  rowBands <- list(list(pi = pi[[1]], color = barColor[1], prefix = prefix[1], title = NULL))
  colBands <- lapply(names(thetaMean), function(layer)
    list(pi = pi[[2]], color = barColor[2], prefix = prefix[2], title = if (multiplex) layer else NULL))
  nets <- lapply(seq_along(thetaMean), function(m) list(row = 1, col = m, mean = thetaMean[[m]]))

  plotParametersGrid(rowBands, colBands, nets, currentOptions, axisTitles = dimLabels, normalize = normalize)
}

#----------------------------------------------------------------------------------
# Multipartite SBM: the functional groups in row of a network are stacked vertically,
# those in column side by side (in the order of the functional groups), as for the data plot
#   piList : list of the block proportions, one element per functional group
#   E      : architecture (matrix with two columns: functional groups in row and col)
#   listMean : list of the connectivity matrices, one per network
#----------------------------------------------------------------------------------
plotMultipartiteParameters = function(listMean, E, piList, namesFG, plotOptions = list(), normalize = FALSE){

  nbFG <- length(piList)
  currentOptions <- parametersOptions(plotOptions, nbFG)
  barColor <- rep_len(currentOptions$bar.color, nbFG)
  prefix <- blockPrefixes(unname(namesFG), currentOptions$vertex.label.name)

  fgRow <- sort(unique(E[, 1]))
  fgCol <- sort(unique(E[, 2]))
  band <- function(fg) list(pi = piList[[fg]], color = barColor[fg], prefix = prefix[fg], title = unname(namesFG[fg]))
  nets <- lapply(seq_len(nrow(E)), function(m)
    list(row = match(E[m, 1], fgRow), col = match(E[m, 2], fgCol), mean = listMean[[m]]))

  plotParametersGrid(lapply(fgRow, band), lapply(fgCol, band), nets, currentOptions, normalize = normalize)
}
