available_models_edges <- c('bernoulli', 'poisson', 'gaussian','ZIgaussian')

#' R6 virtual class for SBM representation (mother class of SimpleSBM, BipartiteSBM, MultipartiteSBM)
#'
#' @import R6
SBM <- # this virtual class is the mother of all subtypes of SBM (Simple or Bipartite)
  R6::R6Class(classname = "SBM",
              ## fields for internal use (referring to the mathematical notation)
              private = list(
                model         = NULL, # characters, the model name: distribution of the edges (bernoulli, poisson, gaussian)
                directed_     = NULL, # vector of logical indicating if networks are directed, when appropriate
                link          = NULL, # the link function (GLM-like)
                invlink       = NULL, # the inverse link function (GLM-like)
                dim           = NULL, # dimension: number of nodes for each group
                dimlab        = NULL, # vector: the type of nodes in row and in col
                pi            = NULL, # vector of parameters for block prior probabilities
                theta         = NULL, # connectivity parameters between edges
                beta          = NULL, # vector of covariates parameters
                Y             = NULL, # network data (matrix or list of matrices)
                X             = NULL, # list of covariates
                Xnodes        = NULL, # List of nodes covariates
                B             = NULL, # List of matrices for the nodes covariates
                Z             = NULL, # indicator/probablities of blocks belonging
                sampling_func = NULL  # a list of functions to sample edge values, depending on the model
              ),
              public = list(
                #' @description constructor for SBM
                #' @param model character describing the type of model
                #' @param directed logical describing if the network data is directed or not
                #' @param dimension dimension of the network data
                #' @param dimLabels labels of each dimension
                #' @param blockProp parameters for block proportions (vector or list of vectors)
                #' @param connectParam list of parameters for connectivity
                #' @param covarParam optional vector of covariates effect
                #' @param covarList optional list of covariates data
                #' @param nodesCovarList optional list of covariates on nodes (rows and cols),
                #' @param nodesCovarParam optional list of vector of node covariates effects on the clustering
                initialize = function(model        = vector("character", 0),
                                      directed     = vector("logical"  , 0),
                                      dimension    = vector("numeric"  , 0),
                                      dimLabels    = vector("character", 0),
                                      blockProp    = vector("numeric"  , 0),
                                      connectParam = vector("list"     , 0),
                                      covarParam   = numeric(length(covarList)),
                                      covarList    = list(),
                                      nodesCovarList = list(),
                                      nodesCovarParam = list()) {
                  ## SANITY CHECK
                  stopifnot(is.character(model), all(model %in% available_models_edges))
                  stopifnot(is.logical(directed))
                  stopifnot(is.character(dimLabels), length(dimLabels) == length(dimension))
                  stopifnot(is.numeric(dimension), all(dimension > 0))
                  stopifnot(is.list(connectParam))
                  stopifnot(all.equal(length(covarParam), length(covarList)))

                  ## MODEL & PARAMETERS
                  private$model      <- model
                  private$directed_  <- directed
                  private$dim        <- dimension
                  private$dimlab     <- dimLabels
                  private$X          <- covarList
                  private$pi         <- blockProp
                  private$theta      <- connectParam
                  private$beta       <- covarParam
                  private$Xnodes     <- nodesCovarList
                  private$B          <- nodesCovarParam
                  private$link <- map(model,
                                      ~switch(.x,
                                              "gaussian"   = function(x) {x},
                                              "ZIgaussian" = function(x) {x},
                                              "poisson"    = function(x) {log(x)},
                                              "bernoulli"  = function(x) {.logit(x)},
                                      )
                  )
                  private$invlink <- map(model,
                                         ~switch(.x,
                                                 "gaussian"   = function(x) {x},
                                                 "ZIgaussian" = function(x) {x},
                                                 "poisson"    = function(x) {exp(x)},
                                                 "bernoulli"  = function(x) {.logistic(x)},
                                         )
                  )

                  private$sampling_func <- map(model,
                                               ~switch(.x,
                                                       "gaussian"   = function(n, param) rnorm (n = n, mean = param$mean, sd = sqrt(param$var)),
                                                       "ZIgaussian" = function(n, param) rbinom(n = n, size = 1, prob = 1 - param$p0) * rnorm(n = n, param$mean, sd = sqrt(param$var)),
                                                       "poisson"    = function(n, param) rpois (n = n, lambda = param$mean) ,
                                                       "bernoulli"  = function(n, param) rbinom(n = n, size = 1, prob   = param$mean)
                                               )
                  )
                },
                #' @description a method to sample a network data for the current SBM (blocks and edges)
                #' @param store should the sampled network be stored (and overwrite the existing data)? Default to FALSE
                #' @return a list with the sampled block and network
                rNetwork = function(store = FALSE) {
                  Zsave <- private$Z
                  Z <- self$rMemberships(store = TRUE)
                  E <- self$rEdges(store = store)
                  if (!store) private$Z <- Zsave
                  list(indMemberships = Z, networkData = E)
                },
                #' @description print method
                #' @param type character to tune the displayed name
                show = function(type = "Stochastic Block Model") {
                  cat(type, "--", self$modelName, "variant\n")
                  cat("=====================================================================\n")
                  cat("Dimension = (", self$nbNodes, ") - (",
                      self$nbBlocks, ") blocks. ",
                      ifelse(self$nbCovariates > 0, self$nbCovariates, "No"), " edge covariate(s).",
                      sapply(seq_along(self$nbNodesCovariates), function(node_type_idx) {
                        return(paste(ifelse(self$nbNodesCovariates[node_type_idx] > 0, self$nbNodesCovariates[node_type_idx], "No")
                                     , names(self$nbNodesCovariates)[node_type_idx], "node covariate(s)."))
                      }),"\n")
                  cat("=====================================================================\n")
                  cat("* Useful fields \n")
                  cat("  $nbNodes, $modelName, $dimLabels, $nbBlocks, $nbCovariates, $nbDyads\n")
                  cat("  $blockProp, $connectParam, $covarParam, $covarList, $covarEffect \n")
                  cat("  $nbNodesCovariates, $nodesCovariates, $nodesCovariatesParam \n")
                  cat("  $expectation, $indMemberships, $memberships \n")
                  cat("* R6 and S3 methods \n")
                  cat("  $rNetwork, $rMemberships, $rEdges, plot(obj), print(obj), coef(obj) \n")
                },
                #' @description print method
                print = function() self$show()
              ),
              ## active binding to access fields outside the class
              active = list(
                #' @field modelName character, the family of model for the distribution of the edges
                modelName    = function(value) {private$model},
                #' @field directed mode of the network data (directed or not or not applicable)
                directed = function(value) {private$directed_},
                #' @field dimLabels vector or list of characters, the label of each dimension
                dimLabels    = function(value) {private$dimlab},
                #' @field nbNodes vector describing the number of the successive elements connecting the network
                nbNodes = function(value) {setNames(private$dim, private$dimlab)},
                #' @field nbCovariates integer, the number of covariates
                nbCovariates = function(value) {length(private$X)},
                #' @field connectParam parameters associated to the connectivity of the SBM, e.g. matrix of inter/inter block probabilities when model is Bernoulli
                connectParam = function(value) {private$theta},
                #' @field covarParam vector of regression parameters associated with the covariates.
                covarParam  = function(value) {private$beta},
                #' @field covarList list of matrices of covariates
                covarList   = function(value) {private$X},
                #' @field covarArray the array of covariates
                covarArray  = function(value) {if (self$nbCovariates > 0) simplify2array(private$X) else return(array())},
                #' @field covarEffect effect of covariates
                covarEffect = function(value) {if (self$nbCovariates > 0) return(roundProduct(private$X, private$beta)) else return(numeric(0))},
                #' @field nbNodesCovariates the dimension of the nodes covariates
                nbNodesCovariates = function(value) {
                   if (is.null(private$Xnodes)){return(integer(0))}
                   res <- vapply(private$Xnodes, function(mat) {
                      if (is.null(mat)){0}else{ncol(mat)}
                     },1)
                   names(res)<- self$dimLabels
                   return(res)
                },
                #' @field nodesCovariates the list of nodes covariates
                nodesCovariates = function(value) {
                  if (any(self$nbNodesCovariates > 0)){
                    res <- private$Xnodes
                    if(is.list(res)){names(res)<- private$dimlab}
                    return(res)
                    }else{
                      return(list())
                    }
                  },
                #' @field nodesCovariatesParam the list of nodes covariates parameters
                nodesCovariatesParam = function(value) {
                  if (any(self$nbNodesCovariates > 0)){
                    res=private$B;
                    if(is.list(res)){names(res) <- private$dimlab}
                    return(res)}else{return(list())}},
                #' @field networkData the network data (adjacency or incidence matrix or list of such object)
                networkData = function(value) {return(private$Y)},
                #' @field expectation expected values of connection under the current model
                expectation = function() {self$predict()}
              )
  )


# ========================================================================================
# PUBLIC S3 METHODS FOR SBM

#' Auxiliary function to check the given class of an object
#'
#' Auxiliary function to check the given class of an object
#' @param  Robject an R6 object inheriting from class SBM
#' @return TRUE or FALSE
#' @export
is_SBM <- function(Robject) {inherits(Robject, "SBM")}

#' Extract model coefficients
#'
#' Extracts model coefficients from objects with class \code{\link[=SBM]{SBM}} and children (\code{\link[=SimpleSBM_fit]{SimpleSBM_fit}},
#' \code{\link[=BipartiteSBM_fit]{BipartiteSBM_fit}})
#'
#' @param object an R6 object inheriting from class SBM_fit (like SimpleSBM_fit or BipartiteSBM_fit)
#' @param type type of parameter that should be extracted. Either 'block' for \deqn{\pi}, 'connectivity' for \deqn{\theta},
#'  or "covariates" for \deqn{\beta}. Default is 'connectivity'.
#' @param ... additional parameters for S3 compatibility. Not used
#' @return vector or list of parameters.
#' @export
coef.SBM <- function(object, type = c( 'connectivity', 'block', 'covariates'), ...) {
  stopifnot(is_SBM(object))
  switch(match.arg(type),
         block        = object$blockProp,
         connectivity = object$connectParam,
         covariates   = object$covarParam)
}

#' Model Predictions
#'
#' Make predictions from an SBM.
#'
#' @param object an R6 object inheriting from class SBM_fit (like SimpleSBM_fit or BipartiteSBM_fit)
#' @param covarList a list of covariates. By default, we use the covariates associated with the model.
#' @param theta_p0 a threshold...
#' @param ... additional parameters for S3 compatibility. Not used
#' @return a matrix of expected values for each dyad
#' @importFrom stats predict
#' @export
predict.SBM <- function(object, covarList = object$covarList, theta_p0 = 0, ...) {
  stopifnot(is_SBM(object))
  object$predict(covarList, theta_p0)
}

#' SBM Plot
#'
#' Basic matrix plot method for SBM object or mesoscopic view
#'
#' @param x an object inheriting from class SBM
#' @param type character for the type of plot: either 'data' (true connection),  'expected' (fitted connection), 'graphon' (block connectivity on the unit square, blocks sized by the block proportions), 'parameters' (connectivity matrix as a heat map, block proportions as bars on the side) or 'meso' (mesoscopic). Default to 'data'. 'graphon' is available for simple, bipartite and multiplex SBM (one panel per layer), 'parameters' for simple, bipartite, multiplex (the heat maps of the layers side by side) and multipartite SBM (one heat map per network, as for the data plot).
#' @param ordered logical: should the rows and columns be ordered according to the clustering? Default to \code{TRUE} (not taken into account for 'meso').
#' @param plotOptions list with parameters for 'meso' type plot and data type plot. Details are given below
#' @param ... additional parameters for S3 compatibility. Not used
#' @details For simple and bipartite SBM, the mesoscopic view draws the graphon as a network: each block is a node whose area is
#' proportional to the block proportion (the largest block of each type of nodes having the same size), and the connectivity between two blocks is an edge whose width and color grow with the
#' connectivity, with the colors of the graphon. The connectivity within a block is drawn as a loop. Edges are curved arrows for directed networks.
#' The list of parameters \code{plotOptions} for this mesoscopic plot is:
#'  \describe{
#'  \item{"seed": }{seed to control the layout (free layout). Default value is NULL}
#'  \item{"title": }{character string for the title. Default value is NULL}
#'  \item{"layout": }{"free" (force-directed: the blocks are placed according to their connectivities), "groups" (one line of blocks per type of nodes, for bipartite SBM) or a matrix with the coordinates of the blocks (one row per block, rows then columns for the bipartite SBM). Default value is NULL: "free" for simple SBM, "groups" for bipartite SBM}
#'  \item{"vertex.color": }{Color of the blocks, one per type of nodes. Default values are taken in a hue palette without the oranges of the connectivities}
#'  \item{"vertex.frame.color": }{Color of the border of the blocks. Default value is NA (no border)}
#'  \item{"vertex.shape": }{"circle", "square", "diamond" or "triangle", one per type of nodes. Default value is "circle": the types of nodes are distinguished by their colors}
#'  \item{"vertex.size": }{Factor multiplying the size of the blocks, one per type of nodes. Default value is 1}
#'  \item{"vertex.label.name": }{Prefix of the labels of the blocks, one per type of nodes. Default value is NULL: the number of the block for a simple SBM, the shortest prefixes of the labels of the dimensions which distinguish them for a bipartite SBM}
#'  \item{"vertex.label.color": }{Default value is "black"}
#'  \item{"vertex.label.size": }{Size of the labels. Default value is 3.5}
#'  \item{"vertex.label.inside": }{The label of a block is drawn inside it when its radius is at least this fraction of the radius of the largest block (for a label of 2 characters, the fraction being proportional to the number of characters), outside it otherwise. Default value is 0.5. Set it to 0 to draw all the labels inside the blocks}
#'  \item{"withinBlock": }{Representation of the connectivity within the blocks for simple SBM: "loop" (a loop, as the other connections) or "fill" (the color of the block). Default value is "loop"}
#'  \item{"edge.threshold": }{Threshold under which the connectivity is not plotted. Default value is -Inf}
#'  \item{"edge.width": }{Factor multiplying the width of the edges. Default value is 1}
#'  \item{"edge.curved": }{Curvature of the edges for directed networks. Default value is 0.2}
#'  \item{"edge.arrow.size": }{Factor multiplying the size of the arrows for directed networks. Default value is 1}
#'  \item{"block.color", "blockAlpha.min", "blockAlpha.max", "limits": }{Colors of the connectivities, as for the graphon (see below)}
#' }
#' For multipartite SBM, the list of parameters \code{plotOptions} for the mesoscopic plot (drawn with ggplot2, the free layout being computed with igraph) is:
#'  \describe{
#'  \item{"seed": }{seed to control the free layout. Default value is NULL}
#'  \item{"title": }{character string for the title. Default value is NULL}
#'  \item{"layout": }{"free" (the blocks are placed according to their connectivities, whatever their functional group), "groups" (one row of blocks per functional group) or a matrix with the coordinates of the blocks (one row per block, in the order of the functional groups). Default value is "free"}
#'  \item{"vertex.color": }{Colors of the functional groups. Default values are taken in a hue palette without the oranges of the connectivities}
#'  \item{"vertex.frame.color": }{Color of the border of the blocks. Default value is NA (no border)}
#'  \item{"vertex.shape": }{"circle", "square", "diamond" or "triangle", one per functional group. Default value is "circle": the functional groups are distinguished by their colors}
#'  \item{"vertex.size": }{Size of the node (default is 1)}
#'  \item{"vertex.size2": }{The second size of the node (e.g. for a rectangle)}
#'  \item{"vertex.label.name": }{Names of the vertices. Default value is the label of the nodes}
#'  \item{"vertex.label.color": }{Default value is  "black"}
#'  \item{"vertex.label.font": }{Default value is 2. Font: 1 plain, 2 bold, 3, italic, 4 bold italic, 5 symbol}
#'  \item{"vertex.label.cex": }{Font size (multiplication factor, device-dependent).Default value is  0.9.}
#'  \item{"vertex.label.dist": }{Distance between the label and the vertex. Default value is  0}
#'  \item{"vertex.label.degree": }{The position of the label in relation to the vertex. default value is 0}
#'  \item{"vertex.label.inside": }{The label of a block is drawn inside it when its radius is at least this fraction of the radius of the largest block (for a label of 2 characters, the fraction being proportional to the number of characters), outside it otherwise. Default value is 0.5}
#'  \item{"edge.threshold": }{Threshold under which the edge is not plotted. Default value is = -Inf}
#'  \item{"edge.color": }{Default value is "gray"}
#'  \item{"edge.width": }{Factor parameter. Default value is 1}
#'  \item{"edge.arrow.size": }{Default value is 1}
#'  \item{"edge.arrow.width": }{Default value is 1}
#'  \item{"edge.lty": }{Line type, could be 0 or "blank", 1 or "solid", 2 or "dashed", 3 or "dotted", 4 or "dotdash", 5 or "longdash", 6 or "twodash". Default value is "solid"}
#'  \item{"edge.curved": }{Default value is = 0.3.}
#' }
#' For type = 'data' or 'expected plot', the list of parameters \code{plotOptions} is
#' \describe{
#'  \item{"legend": }{Boolean. Set TRUE if you want to see the legend. Default value is FALSE}
#'  \item{"legend.title":}{Boolean. Set TRUE if you want to print the title of the legend. Default value is FALSE}
#'  \item{"legend.position":}{Position of the legend. Possible values are 'bottom', 'top','left,'right'. Default value is 'bottom'}
#'  \item{"rowNames":}{Set true if the rownames must be plotted. Default value is FALSE}
#'  \item{"colNames":}{Set true if the colNames must be plotted. Default value is FALSE}
#'  \item{"names.size":}{Numeric. Size (in pts) of the row and column names. Default value is NULL: the size decreases with the number of nodes, so that the names do not overlap on a 5 inches plot}
#'  \item{"line.color": }{Chain of character. The color of the lines separating the blocks. Default value is "white"}
#'  \item{"line.width": }{Numeric. Width of the lines separating the blocks. Default value is NULL: 0.8}
#'  \item{"blockBackground": }{Boolean. Color the background of each block (when a clustering is given), with an opacity growing with the connectivity of the block: the connectivity parameter of the model when it is known (fitted or simulated, without covariates on the edges), the mean of the observed entries of the block otherwise. Default value is TRUE (FALSE for the expected network)}
#'  \item{"block.color": }{Chain of character. The color of the block background. Default value is "#FFA500" (orange)}
#'  \item{"blockAlpha.min", "blockAlpha.max": }{Numeric. Opacity of the blocks with the lowest and highest connectivity. Default values are 0.04 and 0.75}
#'  \item{"blockScale": }{"linear" or "log" (log(1 + x)). Scale of the connectivity mapped to the opacity of the blocks. Default value is NULL: "log" for counts, "linear" otherwise}
#'  \item{"limits": }{Numeric vector of length 2. Range of the connectivity mapped to the opacity of the blocks. Default value is NULL: from 0 to the maximal connectivity (of each network). Set it to compare several plots on the same scale}
#'  \item{"blockLabels": }{Boolean. Label the blocks on the axes, when the names of the nodes are not printed. Default value is TRUE}
#'  \item{"vertex.label.name": }{Prefix of the labels of the blocks, one per type of nodes. Default value is NULL: as for the parameters and mesoscopic plots}
#'  \item{"panel.color": }{Chain of character. Color of the matrix behind the blocks. Default value is "#F0F1F3" (light grey)}
#'  \item{"cell.color": }{Chain of character. Color of the links (binary networks) and of the largest values (gray scale, logarithmic for counts; the zero counts are not drawn). Default value is "#2B2D42"}
#'  \item{"cell.size": }{Numeric. Size of the entries (1: side by side). Default value is NULL: 0.88 for binary networks with at most 100 nodes, 1 otherwise}
#'  \item{"missing.color": }{Chain of character. Color of the cross drawn on the missing values (NA), drawn in white. The diagonal of a simple network (self-loops) is not part of the model and is not marked. Default value is "grey55"}
#'  \item{"title": }{Chain of character. Title of the plot. Default value is NULL}
#'  \item{"graphonColors": }{Boolean. Color the entries with the colors of the graphon (see below) instead of gray levels. Default value is TRUE for \code{type = 'expected'} and FALSE for \code{type = 'data'}}
#'  }
#' For multiplex and multipartite networks, the same options are used (with "nodeNames" instead of "rowNames" and "colNames"); the
#' opacity of the blocks is relative to each network.
#' For type = 'graphon', the blocks are drawn with the colors of the block background of the data plot.
#' The axes are in number of nodes, so that the aspect ratio of the plot reflects the dimensions of the network.
#' The list of parameters \code{plotOptions} is
#' \describe{
#'  \item{"legend", "legend.title", "legend.position", "title", "line.color", "line.width": }{As for the 'data' plot}
#'  \item{"block.color", "blockAlpha.min", "blockAlpha.max": }{As for the 'data' plot}
#'  \item{"limits": }{Numeric vector of length 2. Range of the connectivity values mapped to the colors. Default value is NULL: from 0 to the maximal value (or the range for negative values). Set it to compare several graphons on the same color scale, for instance c(0, 1) for Bernoulli models}
#'  }
#' With covariates on the edges, the 'graphon', 'meso' and 'parameters' plots represent the connectivity parameters, i.e. the residual structure of the network which is not explained by the covariates.
#' With covariates on the nodes, the block proportions are averaged over the nodes.
#' For type = 'parameters', the connectivity matrix is drawn as a heat map (one cell per pair of blocks, with the colors of the graphon and the values),
#' the proportions of the row blocks as bars on the left and those of the column blocks as bars on top. The list of parameters \code{plotOptions} is
#' \describe{
#'  \item{"legend", "legend.title", "legend.position", "title", "block.color", "blockAlpha.min", "blockAlpha.max", "limits": }{As for the graphon}
#'  \item{"values": }{Boolean. Print the value of the connectivity in each cell. Default value is TRUE}
#'  \item{"values.digits", "values.size": }{Number of digits and size of the values. Default values are 2 and 3.5}
#'  \item{"bar.color": }{Colors of the bars and of the labels of the blocks, one per type of nodes. Default values are the colors of the mesoscopic view}
#'  \item{"bar.size": }{Length of the longest bar, as a fraction of the largest side of the matrix. Default value is 0.3}
#'  \item{"bar.max": }{Proportion corresponding to the longest bar. Default value is NULL: the largest proportion. Set it to 1 to compare several plots}
#'  \item{"bar.labels", "labels.size": }{Print the proportions (in percent) at the end of the bars, and their size. Default values are TRUE and 3}
#'  \item{"vertex.label.name": }{Prefix of the labels of the blocks, as for the mesoscopic view}
#'  }
#' For multiplex SBM, the layers are drawn side by side, each with the proportions of the column blocks on top (the marginal connectivity of each layer in the dependent case).
#' The values printed are those of each layer; when the layers follow different distributions, the colors of each layer are given by its connectivities divided by their maximum.
#' For multipartite SBM, the functional groups in row of the networks are stacked vertically and those in column side by side, each network being drawn at their crossing (as for the 'data' plot),
#' with the block proportions of each functional group on the side of its band and its name as title; the bars have the colors of the functional groups in the mesoscopic view (option "bar.color", one per functional group).
#' The colors of each network are rescaled by its maximum when the networks follow different distributions.
#' The parameters plot is also given by \code{\link[=plotMyParameters]{plotMyParameters}}.
#' @return a ggplot2 object for the \code{'data'}, \code{'expected'}, \code{'graphon'} and \code{'parameters'}, and \code{'meso'}. For \code{'meso'}, the coordinates of the blocks are in the attribute \code{"blockLayout"} of the plot (a matrix with one row per block, named by the labels of the blocks): they can be modified and given back in \code{plotOptions$layout}, for instance \code{lay <- attr(plot(mySBM, type = "meso"), "blockLayout")}, then \code{lay["P1", ] <- c(0, 2)} and \code{plot(mySBM, type = "meso", plotOptions = list(layout = lay))}
#' @export
plot.SBM = function(x, type = c('data', 'expected', 'graphon', 'parameters', 'meso'), ordered = TRUE, plotOptions = list(), ...){

  stopifnot(is_SBM(x))
  type <- match.arg(type)
  x$plot(type, ordered, plotOptions)
}

#' Extract model fitted values
#'
#' Extracts fitted values for object with class (\code{\link[=SimpleSBM_fit]{SimpleSBM_fit}},
#' \code{\link[=BipartiteSBM_fit]{BipartiteSBM_fit}}) or \code{\link[=MultipartiteSBM_fit]{multipartitepartiteSBM_fit}})
#'
#' @param object an R6 object inheriting from SimpleSBM_fit,  BipartiteSBM_fit or MultipartiteSBM_fit
#' @param ... additional parameters for S3 compatibility. Not used
#' @return a matrix of expected fitted values for each dyad
#' @importFrom stats fitted
#' @export
fitted.SBM <- function(object,  ...) {
  stopifnot(is_SBM(object))
  stopifnot(inherits(object, "SimpleSBM") |
              inherits(object, "BipartiteSBM") |
              inherits(object, "MultipartiteSBM")
  )
  object$predict()
}
