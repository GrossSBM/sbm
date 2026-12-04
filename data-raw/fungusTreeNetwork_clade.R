## Adds the clade of the trees (conifers or broadleaved trees) to the data set
## fungusTreeNetwork. Conifers are the gymnosperms of the data set (genera Abies,
## Cedrus, Cupressus, Larix, Picea, Pinus, Pseudotsuga, Taxus, Thuja and Tsuga), the
## other trees being broadleaved angiosperms.
## To be run from the root of the package: Rscript data-raw/fungusTreeNetwork_clade.R

load("data/fungusTreeNetwork.rda")
conifers <- c("Abies", "Cedrus", "Cupressus", "Larix", "Picea", "Pinus", "Pseudotsuga",
              "Taxus", "Thuja", "Tsuga")
genus <- sub(" .*", "", as.character(fungusTreeNetwork$tree_names))
fungusTreeNetwork$tree_clade <- factor(ifelse(genus %in% conifers, "conifer", "broadleaved"),
                                       levels = c("conifer", "broadleaved"))
stopifnot(sum(fungusTreeNetwork$tree_clade == "conifer") == 25)
## the clade comes after the names of the trees
fungusTreeNetwork <- fungusTreeNetwork[c("tree_names", "tree_clade", "fungus_names",
                                         "tree_tree", "fungus_tree", "covar_tree")]
save(fungusTreeNetwork, file = "data/fungusTreeNetwork.rda", compress = "xz")
