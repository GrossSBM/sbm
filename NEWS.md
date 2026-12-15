# sbm (development version)

## Block order

* `$reorder()` of simple and bipartite fits gains an argument `order` to number the blocks as wanted after the estimation, e.g. `fit$reorder(c(1, 3, 2, 4))` or, for a bipartite fit, `fit$reorder(list(row = c(1, 3, 2, 4), col = NULL))` (named `row`/`col` or by the `dimLabels`; `NULL` keeps the order of a dimension). All the outputs and plots then follow this order. Without argument, the blocks are sorted by decreasing expected connectivity, as after the estimation. `$reorder()` now returns the fit invisibly
* `$reorder()` also permutes the zero-inflation probabilities `p0` of the ZI gaussian model

## Initialization of simple and bipartite SBM

* new option `classifInit` in `estimOptions` of `estimateSimpleSBM()` and `estimateBipartiteSBM()`: additional initializations of the variational EM algorithm, on top of the default exploration of **blockmodels**. `classifInit = "kmeans"` adds k-means clusterings of the nodes according to their connections (row and column of each node for a directed network; rows and columns separately for a bipartite network) for every number of blocks explored; a clustering supplied by the user (vector, or list of two vectors for a bipartite SBM), or a list of such clusterings, can also be given. Blocks are then split and merged again from the new solutions. This helps when the default exploration, which splits one block at a time, misses a partition requiring several blocks to be split together (e.g. compartments of a food web)

## Data and vignettes

* `war`: new entry `countries`, the periods of existence of the 172 countries (Correlates of War State System Membership list, v2016; script in `data-raw/`); the igraph objects are upgraded to the current igraph format. The documentation says that the two networks do not have the same nodes, nor in the same order
* the war/alliance vignette matched the two networks by the position of the countries, not by their names, so that its two layers did not describe the same countries: the countries are now matched by name, all the 172 countries being kept (a country absent from a network has no edge in it: zeros, not missing values). New section on the pairs of countries which never coexisted, set to `NA`
* `fungusTreeNetwork`: new entry `tree_clade`, the clade of each tree (factor, "conifer" or "broadleaved"); the entries are documented with their actual names (script in `data-raw/`)
* the tree/fungus vignette follows the ecological analysis of the four models: core and periphery (binary), phylogenetic signal (weighted), residual gradient once the distances are accounted for (covariates), modularity, connectors and nestedness (bipartite), and an alluvial plot following the trees from one model to the next, colored by clade. The fungus dimension of the bipartite fit is now labelled `fungus` (was `fungis`)

## Bug fixes

* `estimateMultiplexSBM(dependent = TRUE)`: missing values are now handled (#28), under the missing at random assumption, instead of making **blockmodels** stop with an error: a dyad contributes through the marginal law of the layers observed on it (sum of the probabilities of the compatible combinations of values for Bernoulli layers, gaussian marginal for Gaussian layers), a dyad observed on no layer being ignored. Requires the version of **blockmodels** handling missing values in its dependent multiplex models

## Graphics

* new look of the matrix plots (`type = 'data'` and `'expected'`, `plotMyMatrix()`, `plotMyMultiplexMatrix()`, `plotMyMultipartiteMatrix()`), and the same colors for the graphon, parameters and mesoscopic plots: light grey matrix, dark links, orange blocks, white lines between the blocks. New options `panel.color`, `cell.color`, `cell.size`, `missing.color`; the default `block.color` is now orange and `line.color` white
* the opacity of the background of a block is given by the connectivity parameter of the model (fitted or simulated) when it is known, and no more by the mean of the entries of the block; on a log scale for counts (new option `blockScale`), with the new option `limits` to compare several plots on the same scale
* missing values (`NA`) are marked by a cross (white cell), instead of being drawn as zeros; the diagonal of simple networks, not part of the model, is not marked
* the blocks are labelled on the axes (new options `blockLabels` and `vertex.label.name`), with the labels of the parameters and mesoscopic plots
* counts are drawn on a logarithmic gray scale, the zero counts being transparent; the links of the binary networks of a multipartite or multiplex network mixing models stay black

* new plot type `type = 'parameters'` for simple, bipartite, multiplex and multipartite SBM: the connectivity matrix as a heat map (one cell per pair of blocks, with its value and the colors of the graphon), the row block proportions as bars on the left and the column block proportions as bars on top. For multiplex SBM, the heat maps of the layers are side by side (the marginal connectivity of each layer in the dependent case); with layers of different models, the colors of each layer are rescaled by its maximum, the printed values being unchanged. For multipartite SBM, one heat map per network, arranged as in the data plot, with the block proportions of each functional group on the side of its band (in the colors of the functional groups of the mesoscopic view)
* new function `plotMyParameters()` to draw this plot from the parameters of an SBM

## Multipartite SBM

* new option `classifInit` in `estimOptions` of `estimateMultipartiteSBM()`: an initial clustering (a list named with the functional groups), from which the search of the numbers of blocks starts; with fixed numbers of blocks, it is the starting point of the variational EM algorithm
* parallel computing with **future** (**GREMLINS** >= 0.2.2): if no plan is set by the user, a `multisession` plan with `nbCores` workers is used during the estimation, and the plan of the user is restored afterwards. It works on all the platforms (no forking); the GREMLINS progress bar is no more disabled under Positron
* `$storedModels`: the numbers of blocks of the functional groups (and the number of parameters) were wrongly assigned when **GREMLINS** orders the functional groups differently from `dimLabels`
* `plot(type = "expected")` failed for multipartite networks including simple networks (missing values on the diagonal)
* new vignette *Stochastic Block Models for Multipartite networks: principle*: the model, its inference and an illustration on simulated data (fixed numbers of blocks, initial clustering, missing data and prediction, parallel computing); moved from **GREMLINS**, which is to be used through **sbm**
* reference to the published version of Bar-Hen, Barbillon and Donnet (2022), Statistical Modelling

## Multiplex SBM

* dependent Bernoulli multiplex SBM (`estimateMultiplexSBM(dependent = TRUE)` and `sampleMultiplexSBM(dependent = TRUE)`) with any number of layers, no more only two. The connectivity parameters are the probabilities of the 2^nbLayers combinations of values over the layers, `connectParam$prob000`, ..., `connectParam$prob111` for three layers (the k-th character being the value on the k-th layer). The marginal connectivity of each layer (used by `predict()` and by the plots) is the sum of the probabilities of the combinations with a 1 on this layer. A warning is given beyond 10 layers, the number of parameters growing as 2^nbLayers. With two layers, the parameters and the simulated networks are unchanged
* independent Bernoulli multiplex SBM (`estimateMultiplexSBM(dependent = FALSE)` with all the layers Bernoulli, all directed or all undirected, and without missing values) are now fitted by **blockmodels** (`BM_bernoulli_multiplex_independent`, requires blockmodels >= 1.2.1.9000) instead of **GREMLINS**, which is much faster. The other independent multiplex (Poisson or Gaussian layers, mixed models, missing values) are still fitted by **GREMLINS**, as are multipartite networks: `estimateMultipartiteSBM()` on the same list of networks gives the GREMLINS fit, for comparison. With blockmodels, `nbBlocksRange` bounds the total number of blocks (rows + columns for bipartite networks), `classifInit`, `initBM`, `maxiterVE` and `maxiterVEM` are not used, and the `index` of `$setModel()` is the `indexModel` of `$storedModels` (as in the dependent case)
* ICL of the multiplex SBM fitted by **blockmodels** (dependent layers, and independent Bernoulli layers): with the development version of **blockmodels**, the penalty on the connectivity parameters uses `log(number of dyads)` instead of `log(nbLayers * number of dyads)`, each dyad carrying a vector of `nbLayers` values. The ICL values change and so may the selected numbers of blocks. For Gaussian multivariate layers, `nbParams` in `$storedModels` now counts `nbLayers(nbLayers+1)/2` parameters for the symmetric covariance matrix (instead of `nbLayers^2`). The multiplex SBM fitted by **GREMLINS** are not affected
* `$setModel()` now works for dependent multiplex SBM (it failed, looking for a GREMLINS object): `index` is the `indexModel` of the model in `$storedModels`, i.e. the number of blocks for simple networks

# sbm 1.0.0 [2026-11-09]

## Covariates on the nodes

* `estimateSimpleSBM()` and `estimateBipartiteSBM()` gain an argument `nodesCovariates`: covariates on the nodes, driving the block memberships (the block proportions depend on the covariates of each node through a multinomial logistic regression). New field `$nbNodesCovariates`
* new vignette *Stochastic Block Models with covariates on nodes*

## Missing data

* simple and bipartite SBM handle missing values (`NA`) in the network: the missing dyads are not taken into account in the likelihood, nor in the penalty of the ICL
* the help pages of `estimateSimpleSBM()`, `estimateBipartiteSBM()`, `estimateMultipartiteSBM()` and `estimateMultiplexSBM()` describe how missing values are handled: they are ignored (missing at random) except for dependent multiplex SBM, where they are still replaced by zeros
* requires **blockmodels** (>= 1.2.1)

## Graphics: all the plot methods return ggplot2 objects

* the mesoscopic view (`type = 'meso'`) of simple, bipartite and multipartite SBM is now drawn with **ggplot2** (instead of **igraph**): each block is a node whose area is proportional to its proportion, the edges (and loops) are colored and sized according to the connectivity. For multipartite SBM, the functional groups are distinguished by the colors of the nodes, with a free layout or one row per functional group (`layout = 'groups'`); the coordinates of the blocks are returned in the attribute `blockLayout` and can be modified and given back with the option `layout`
* new plot type `type = 'graphon'` for simple, bipartite and multiplex SBM: the block connectivity drawn on the unit square, blocks sized by the block proportions (one panel per layer for multiplex SBM, the marginal connectivity of each layer in the dependent case)
* new function `plotMyGraphon()` to draw the graphon of an SBM from its parameters
* matrix plots (`type = 'data'`): each block gets a background whose opacity grows with its mean value (options `blockBackground`, `block.color`, `blockAlpha.min`, `blockAlpha.max`)
* expected networks (`type = 'expected'`) drawn with the colors of the graphon (option `graphonColors`)
* matrix plots: the labels of the dimensions are now the axis titles (instead of facet strips), missing values (diagonal of simple SBM) are drawn in white, the names of the nodes are aligned with their row/column (option `names.size`)
* multipartite and multiplex matrix plots share the block background and the color scale of simple and bipartite SBM; for multiplex SBM, the layers are written on top of the panels and the nodes at the bottom and on the right
* `plotAlluvial()`: names of the axes kept, stripes colored by the first clustering, clusters reordered to limit the crossings, invisible return

## Multiplex SBM

* the blocks of dependent multiplex fits are reordered as in the independent case (decreasing connectivity summed over the layers)
* `estimateMultiplexSBM(dependent = TRUE)` accepts a named list of layers

## Bug fixes

* the model is checked against the network data when fitting an SBM: the bernoulli model requires a binary network and the poisson model integer entries (error); fitting a poisson or gaussian model on a binary network gives a warning
* `predict()` and `fitted()` of Bernoulli models with covariates on the edges (simple and bipartite SBM) now return the expected network under the block memberships, i.e. the sum over the blocks (q,l) of Z[i,q] Z[j,l] logistic(logit(mean[q,l]) + covariates effect). The previous formula, logistic(Z logit(mean) Z' + covariates effect), was exact only for indicator memberships (#3). Consistent with **blockmodels** 1.2.1.
* `predict()` now uses its argument `covarList`; it was ignored and the covariates of the fit were always used.

## Other changes

* new option `explorationDirection` in `estimOptions` of `estimateBipartiteSBM()`, passed to **blockmodels** to drive the exploration of the numbers of blocks towards a given pair (row, col) (#20, Louis Lacoste)
* Louis Lacoste joins the authors; Jean-Benoist Leger and Julie Aubert are credited as contributors
* no ICL plot in `$optimize()` when `verbosity = 0`
* vignettes rewritten with **quarto**: new vignette *Stochastic Block Models: principle and illustration*, the vignette *SBM_with_covariates* replaced by the fungus/tree case study, models recalled in callouts with a common notation; the fits are precomputed (scripts in `dev/`)
* pkgdown site with Bootstrap 5, README rewritten

# sbm 0.4.7 [2024-09-16]

* remove spelling.out file causing NOTE on CRAN
* un-naming `$penalty` for bipartite
* updating arXiv links in DESCRIPTION

# sbm 0.4.6 [2024-01-31]

* fixing use of \itemize in documentation 
* remove warnings due to deprecated function in igraph

# sbm 0.4.5 [2023-01-04]

* included a fix for purrr version 1.0.0

# sbm 0.4.4 [2022-08-24]

* small bug fixes
* comply to new CRAN policy for HTML5 in documentation files

# sbm 0.4.3 [2021-06-09]

* minor changes
   - comply with new faceting scale checks in ggplot2
   - avoid testing on Windows when multi-core is not available
   - save output of multiplex vignette to save time during CRAN check

# sbm 0.4.2

* minor changes (encoding)

# sbm 0.4.1

* advanced plotting functions for multilayer/multiplex SBM
* enhanced support for multiplex SBM
* simplification/restructuration of classes
* fix in prediction of Bipartite and Simple SBM (#7)
* fix in selectModels for Bipartite SBM

# sbm 0.4.0 - major [unreleased]

* first support for multiplex SBM
* improvements of multipartite classes

# sbm 0.3.0 - major [unreleased]

* support for multipartite SBM
* improvement of the plot methods
* change of denomination for dataset fungusTreeNetwwork
* fix bug that made estimOptions not to be taken into account in optimize
* fix bug for displaying field covarArray in the absence of any covariate

# sbm 0.2.2 - minor release

* added fields dimLabels and covarArray for class SBM
* added fields nbConnectParam, penalty and entropy  for simple and bipartite SBM (sampler and fit)
* changing roundProduct function to work on list of covariates

# sbm 0.2.1 - minor release

* various bug fixes, especially for directed network in Simple SBM, covariates for Bipartite LBM
* tests for consistency amended to hopefully avoid random errors on CRAN
* tests for covariates and directed networks
* tests for S3 methods (coef, fitted, predict)

# sbm 0.2.0 - first CRAN release

* Support for Simple and Bipartite SBM, undirected and directed with Bernoulli, Poisson and Gaussian emission law of the edges
* Added a `NEWS.md` file to track changes to the package.
