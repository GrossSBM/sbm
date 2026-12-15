## Adds to the data set `war` the periods of existence of the countries, from
## the Correlates of War State System Membership list, v2016:
##   Correlates of War Project. 2017. "State System Membership List, v2016."
##   https://correlatesofwar.org/data-sets/state-system-membership/
## (file data-raw/states2016.csv, downloaded from
##  https://correlatesofwar.org/wp-content/uploads/states2016.csv).
## Also upgrades the igraph objects to the current igraph format.
##
## Run from the root of the package:
##   Rscript data-raw/war_countries.R

library(igraph)
load("data/war.rda")
war$alliance    <- upgrade_graph(war$alliance)
war$belligerent <- upgrade_graph(war$belligerent)

states <- read.csv("data-raw/states2016.csv")
countries <- union(V(war$alliance)$name, V(war$belligerent)$name)
stopifnot(all(countries %in% states$statenme))

## one row per period of existence (a country may have several periods)
periods <- states[states$statenme %in% countries,
                  c("statenme", "stateabb", "ccode", "styear", "endyear")]
names(periods) <- c("name", "abbreviation", "code", "start", "end")
periods <- periods[order(match(periods$name, countries), periods$start), ]
rownames(periods) <- NULL
war$countries <- periods

save(war, file = "data/war.rda", compress = "xz")
