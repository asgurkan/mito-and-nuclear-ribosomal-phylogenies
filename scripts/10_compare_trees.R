# Robinson-Foulds distances between the six summary trees (2 markers x 3 methods).
# Trees are compared unrooted. With 25 tips each tree has 22 non-trivial splits,
# so the largest possible distance is 44; the normalised distance is RF / 44.
#
# usage: Rscript scripts/10_compare_trees.R      # -> results/rf_distances.tsv
source("scripts/trees.R")
suppressMessages(library(phangorn))

trees <- lapply(read_all_trees(), unroot)
pairs <- t(combn(names(trees), 2))

rf <- data.frame(tree1 = pairs[, 1], tree2 = pairs[, 2])
rf$rf <- mapply(function(a, b) RF.dist(trees[[a]], trees[[b]]), rf$tree1, rf$tree2)
rf$rf_normalised <- round(rf$rf / (2 * (Ntip(trees[[1]]) - 3)), 3)

write.table(rf, "results/rf_distances.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(rf, row.names = FALSE)
