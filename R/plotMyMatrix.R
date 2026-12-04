#' Plot an adjacency or incidence Matrix
#'
#' @param Mat  : a matrix representing the network
#' @param dimLabels : a vector of length 1 or 2 specifying the types of nodes in row and col  (functional group) (Default is \code{NULL})
#' @param clustering : a list of length 2 specifying a clustering on row and col
#' @param plotOptions : a list providing options. See details below.
#' @details The list of parameters \code{plotOptions} for the matrix plot is
#'  * "legend":  Boolean. Set TRUE if you want to see the legend. Default value is FALSE
#'  * "legend.title":  Boolean. Set TRUE if you want to print the title of the legend. Default value is FALSE
#'  * "legend.position":  Position of the legend. Possible values are 'bottom', 'top','left,'right'. Default value is 'bottom'
#'  * "rowNames":  Set true if the rownames must be plotted. Default value is FALSE
#'  * "colNames":  Set true if the colNames must be plotted. Default value is FALSE
#'  * "names.size":  Numeric. Size (in pts) of the row and column names. Default value is NULL: the size decreases with the number of nodes, so that the names do not overlap on a 5 inches plot
#'  * "line.color":  Chain of character. The color of the lines separating the blocks. Default value is "white"
#'  * "line.width":  Numeric. Width of the lines separating the blocks. Default value is NULL: 0.8
#'  * "title":  Chain of character. Title of the plot. Default value is NULL
#'  * "blockBackground":  Boolean. Color the background of each block (when a clustering is given), with an opacity growing with the connectivity of the block: the connectivity parameter of the model when it is known (fitted or simulated, without covariates on the edges), the mean of the observed entries of the block otherwise. Default value is TRUE (FALSE for the expected network)
#'  * "block.color":  Chain of character. The color of the block background. Default value is "#FFA500" (orange)
#'  * "blockAlpha.min", "blockAlpha.max":  Numeric. Opacity of the blocks with the lowest and highest connectivity. Default values are 0.04 and 0.75
#'  * "blockScale":  "linear" or "log" (log(1 + x)). Scale of the connectivity mapped to the opacity of the blocks. Default value is NULL: "log" for counts, "linear" otherwise
#'  * "limits":  Numeric vector of length 2. Range of the connectivity mapped to the opacity of the blocks. Default value is NULL: from 0 to the maximal connectivity (of each network). Set it to compare several plots on the same scale
#'  * "blockLabels":  Boolean. Label the blocks on the axes, when the names of the nodes are not printed. Default value is TRUE
#'  * "vertex.label.name":  Prefix of the labels of the blocks, one per type of nodes. Default value is NULL: as for the parameters and mesoscopic plots
#'  * "panel.color":  Chain of character. Color of the matrix behind the blocks. Default value is "#F0F1F3" (light grey)
#'  * "cell.color":  Chain of character. Color of the links (binary networks) and of the largest values (gray scale, logarithmic for counts; the zero counts are not drawn). Default value is "#2B2D42"
#'  * "cell.size":  Numeric. Size of the entries (1: side by side). Default value is NULL: 0.88 for binary networks with at most 100 nodes, 1 otherwise
#'  * "missing.color":  Chain of character. Color of the cross drawn on the missing values (NA), drawn in white. The diagonal of a simple network (self-loops) is not part of the model and is not marked. Default value is "grey55"
#'
#' @return a ggplot object corresponding to the plot
#' @export
#'
#' @examples
#' M <- matrix(sample(c(0,1),900,replace=TRUE),30,30)
#' plotMyMatrix(M, dimLabels = c('individulals'), plotOptions= list(legend = FALSE))
#' M2 <- matrix( rpois(800,10),40,20)
#' plotMyMatrix(M2, dimLabels = c(row = 'reader',col = 'book'), plotOptions = list(legend = TRUE))
#'

plotMyMatrix = function(Mat, dimLabels = c(row = 'row', col = 'col'), clustering = NULL, plotOptions = NULL){


  if (length(dimLabels) == 1){dimLabels = rep(dimLabels,2); names(dimLabels)  =c('row','col')}
  if (is.null(names(dimLabels))){names(dimLabels) = c('row','col')}

  g <- plotMatrix(Mat, dimLabels = dimLabels, clustering, plotOptions)
  g
}
