# Shared by 10_compare_trees.R and fig_trees.R: reads the six summary trees in results/trees/
# with their support values as node labels (UFBoot in %, posterior probabilities as 0-1).
suppressMessages({library(ape); library(treeio)})

outgroups <- c("Rhagophthalmus_giganteus", "Sinopyrophorus_schimmeli",
               "Melanotus_villosus", "Chauliognathus_opacus")
root_taxon <- "Chauliognathus_opacus"   # Cantharidae, the most distant family

support_labels <- function(tree, data, column) {
  n <- Ntip(tree)
  tree$node.label <- as.numeric(data[[column]][match(n + seq_len(tree$Nnode), data$node)])
  tree
}

read_iqtree <- function(file) read.tree(file)

read_mrbayes_tree <- function(file) {
  x <- read.mrbayes(file)
  support_labels(as.phylo(x), as_tibble(x), "prob")
}

read_beast_tree <- function(file) {
  x <- read.beast(file)
  tree <- support_labels(as.phylo(x), as_tibble(x), "posterior")
  attr(tree, "data") <- as_tibble(x)      # keeps the branch rates for the figure
  tree
}

read_all_trees <- function(dir = "results/trees") {
  trees <- list(
    mito_ML      = read_iqtree(file.path(dir, "mito_iqtree.contree")),
    mito_MrBayes = read_mrbayes_tree(file.path(dir, "mito_mrbayes.con.tre")),
    mito_BEAST   = read_beast_tree(file.path(dir, "mito_beast_mcc.tree")),
    rDNA_ML      = read_iqtree(file.path(dir, "rdna_iqtree.contree")),
    rDNA_MrBayes = read_mrbayes_tree(file.path(dir, "rdna_mrbayes.con.tre")),
    rDNA_BEAST   = read_beast_tree(file.path(dir, "rdna_beast_mcc.tree")))
  lapply(trees, function(t) { t$tip.label <- gsub("'", "", t$tip.label); t })
}

# "Drilaster_sp_FM16" -> "Drilaster sp."
pretty_names <- function(x) gsub("_", " ", sub("_sp_FM[0-9]+$", " sp.", x))
