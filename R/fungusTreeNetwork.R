#' fungus-tree interaction network
#'
#' This data set provides information about \eqn{154} fungi sampled on \eqn{51} tree species.
#'
#' @format A list with the following entries:
#' * tree_names: names of the tree species (51). Some entries group several species, given in parentheses (e.g. "Large Maples (Acer platanoides, Acer pseudoplatanus)")
#' * tree_clade: clade of each tree, a factor with levels "conifer" (gymnosperms: 25 trees of the genera Abies, Cedrus, Cupressus, Larix, Picea, Pinus, Pseudotsuga, Taxus, Thuja and Tsuga) and "broadleaved" (angiosperms: 26 trees)
#' * fungus_names: names of the fungus species (154)
#' * tree_tree: weighted tree-tree interactions (number of common fungal species two tree species host), a 51 x 51 matrix
#' * fungus_tree: binary fungus-tree interactions (1 if the fungus was recorded on the tree), a 154 x 51 matrix
#' * covar_tree: covariates associated to pairs of trees, a list of three 51 x 51 matrices (genetic, taxonomic and geographic distances)
#'
#' @source Vacher, Corinne, Dominique Piou, and Marie-Laure Desprez-Loustau. "Architecture of an antagonistic tree/fungus network: the asymmetric influence of past evolutionary history." PloS one 3.3 (2008): e1740.
"fungusTreeNetwork"
