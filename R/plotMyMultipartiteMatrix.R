#' Plot the matrices corresponding to a Multipartite Network
#'
#' @param listSBM  : a list of objects representing the multipartite network (see)
#' @param memberships : a list of length equal to the number of Functional Groups providing the clusterings inside each group.
#' @param plotOptions : a list containing the options. See details.
#' @details plotOptions is a list containing the following items
#'  * "normalized": Boolean. TRUE if the various matrices are presented in the same scale (between O and 1). FALSE otherwise. Default value FALSE
#'  * "compact": Boolean. Default value is TRUE if you ask for the matrices to be transposed to have a more compact view
#'  * "legend":  Boolean. Set TRUE if you   want to see the legend. Default value is FALSE
#'  * "legend.title":  Boolean. Set TRUE if you want to print the title of the legend. Default value is FALSE
#'  * "legend.position":  Position of the legend. Possible values are 'bottom', 'top','left,'right'. Default value is 'bottom'
#'  * "nodeNames":  Set true if the node Names must be plotted. Default value is FALSE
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
#'  * "graphonColors":  Boolean. Color the entries with the colors of the graphon (from \code{blockAlpha.min} to \code{blockAlpha.max} opacity of \code{block.color}) instead of white to black. Ignored for binary matrices. Default value is FALSE
#'
#' @return a ggplot object corresponding to the plot
#' @export
#'
#' @examples
#' data("multipartiteEcologicalNetwork")
#' Net <- multipartiteEcologicalNetwork
#' type='bipartite'
#' model = 'bernoulli'
#' directed = FALSE
#' listNet <- list()
#' listNet[[1]] = defineSBM(Net$Inc_plant_ant,
#'                          model,type,directed,
#'                          dimLabels = c(row = "Plants", col = "Ants"))
#' listNet[[2]] = defineSBM(Net$Inc_plant_bird,model,type,directed,
#'                       dimLabels =c(row = "Plants",col = "Birds"))
#' plotMyMultipartiteMatrix(listNet,plotOptions=list(legend = TRUE,title='Ecology'))
#'
#' listNet <- list()
#' listNet[[1]] <- defineSBM(matrix(rbinom(1000,1,0.5),20,50),
#'                    model = 'bernoulli',
#'                    type  ='bipartite', directed = NA,
#'                    dimLabels = c(row="Questions",col="Students"))
#' listNet[[2]] <- defineSBM(matrix(rpois(20*30,8),30,20),
#'                    model = 'poisson',
#'                    type  ='bipartite',directed = NA,
#'                    dimLabels = c(row="Competences",col="Questions"))
#' plotMyMultipartiteMatrix(listNet,plotOptions=list(legend = TRUE,compact = FALSE))
#' plotMyMultipartiteMatrix(listNet,plotOptions=list(legend = TRUE,normalized =  TRUE))
#'
#'
#'

plotMyMultipartiteMatrix = function(listSBM, memberships = NULL, plotOptions = list()){


  #########################

  myMSBMObject <- MultipartiteSBM_fit$new(listSBM)


  E <- myMSBMObject$architecture

  if (!is.null(memberships)) myMSBMObject$probMemberships <- lapply(memberships, as_indicator)
  ordered <- ifelse(is.null(memberships), FALSE, TRUE)
  g <- myMSBMObject$plot(type='data', ordered = ordered, plotOptions)
  g
}



