#' War data set
#'
#' This dataset contains two networks where the nodes are countries and an
#' edge in network "belligerent" means that the two countries have been at
#' least once at war between years 1816 to 2007 while an edge in network "alliance"
#' means that the two countries have had a formal alliance between years 1816 to 2012.
#' The network `alliance` only contains the countries with at least one alliance (171
#' countries), and the network `belligerent` the countries which have been at war at
#' least once (83 countries): a country absent from a network has no edge in it. The
#' two networks do not have the same nodes, nor the same order of the nodes: they
#' have to be matched by the names of the countries.
#' @format A list with 3 entries:
#' * `alliance`, `belligerent`: two undirected igraph objects. The nodes have the
#'   attribute 'name' (the country name). The graphs have two attributes: 'power' (a
#'   score related to military power of each country: the higher, the better) and
#'   'trade' (a matrix of scores related to the trade effort between pairs of countries).
#' * `countries`: a data frame giving the periods of existence of the 172 countries
#'   of the two networks as independent states (from the State System Membership list
#'   of the Correlates of War project, v2016), one row per period (a country may have
#'   several periods, e.g. Germany 1816-1945 and since 1990): `name`, `abbreviation`
#'   and `code` (Correlates of War abbreviation and code), `start` and `end` (years).
#'   Two countries which never existed at the same time could neither be allied nor
#'   at war.
#'
#' @references Sarkees, Meredith Reid and Frank Wayman (2010). Resort to War: 1816 - 2007. Washington DC: CQ Press.
#' @references Gibler, Douglas M. 2009. International military alliances, 1648-2008. CQ Press
#' @references Correlates of War Project. 2017. State System Membership List, v2016. <https://correlatesofwar.org/data-sets/state-system-membership/>
#' @examples
#' data(war)
#' class(war$belligerent)
#' igraph::gorder(war$alliance)
#' igraph::gorder(war$belligerent)
#' igraph::edges(war$alliance)
#' igraph::graph_attr_names(war$alliance)
#' head(war$countries)
#' @source networks were extracted from <https://correlatesofwar.org/>
"war"
