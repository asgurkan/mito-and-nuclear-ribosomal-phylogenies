# Tree figures.
#   figures/ml_trees.png            ML trees of both markers; UFBoot < 95 written, >= 95 as a dot
#   figures/mrbayes_tanglegram.png  MrBayes consensus trees, mito vs rDNA; PP < 0.95 written
#   figures/beast_tanglegram.png    BEAST MCC trees, branches coloured by their clock rate
# Magenta: taxa whose position differs between the mito and rDNA trees. Grey: outgroups.
#
# usage: Rscript scripts/fig_trees.R
source("scripts/trees.R")
suppressMessages(library(phytools))

MITO <- "#C77700"; RDNA <- "#1F7A8C"; MOVED <- "#B8235A"; OUTGROUP <- "#8A8A8A"; INK <- "#1B1B1B"
moved <- c("Drilaster_sp_FM16", "Stenocladius_sp_FM17", "Photinus_pyralis", "Photinus_signaticollis",
           "Lucidina_sp_FM13", "Curtos_bilineatus", "Aquatica_lateralis")

trees <- read_all_trees()
rooted <- function(t) ladderize(root(t, root_taxon, resolve.root = TRUE, edgelabel = TRUE), right = FALSE)
tip_colour <- function(tips) ifelse(tips %in% moved, MOVED, ifelse(tips %in% outgroups, OUTGROUP, INK))
weak <- function(support, cutoff) {        # labels only for support below the cutoff
  s <- suppressWarnings(as.numeric(support))
  ifelse(!is.na(s) & s < cutoff, as.character(round(s, 2)), "")
}


# ---- ML trees, side by side ----
plot_ml <- function(t, title, colour) {
  support <- suppressWarnings(as.numeric(t$node.label))
  depth <- max(node.depth.edgelength(t))
  tips <- t$tip.label
  t$tip.label <- pretty_names(tips)
  plot(t, tip.color = tip_colour(tips), font = 3, cex = 1.1, edge.color = colour, edge.width = 2.2,
       label.offset = 0.01 * depth, x.lim = 1.42 * depth)
  nodelabels(weak(support, 95), frame = "none", adj = c(1.15, -0.4), cex = 0.9, col = "#555555")
  nodelabels(node = Ntip(t) + which(support >= 95), pch = 19, cex = 0.7, col = INK)
  add.scale.bar(x = 0.95 * depth, y = 3, cex = 0.85, lwd = 1.8)
  title(title, adj = 0, cex.main = 1.4, col.main = colour)
}

png("figures/ml_trees.png", width = 3200, height = 1750, res = 220)
par(mfrow = c(1, 2), mar = c(1, 0.3, 2.2, 0.3))
plot_ml(rooted(trees$mito_ML), "Mito ML (13 PCGs, 12 partitions)", MITO)
plot_ml(rooted(trees$rDNA_ML), "rDNA ML (18S + 28S)", RDNA)
invisible(dev.off())


# ---- tanglegrams ----
# Edge colours have to be looked up after cophylo() has rotated the trees,
# so each branch is identified by the set of tips below it.
tips_below <- function(t, node) {
  if (node <= Ntip(t)) t$tip.label[node] else sort(extract.clade(t, node)$tip.label)
}
branch_key <- function(t, node) paste(tips_below(t, node), collapse = "|")

rate_colour <- function(rate) {
  ramp <- colorRamp(c("#2a78d6", "#b9b8b2", "#eb6834"))    # slow - mean - fast
  x <- (pmin(pmax(log2(rate), -1.3), 1.3) + 1.3) / 2.6
  rgb(ramp(x), maxColorValue = 255)
}

edge_rate_colours <- function(t, original) {
  d <- attr(original, "data")
  rates <- setNames(d$rate, sapply(d$node, branch_key, t = original))
  sapply(t$edge[, 2], function(node) rate_colour(rates[[branch_key(t, node)]]))
}

rate_legend <- function() {
  par(mar = rep(0.3, 4))
  plot.new()
  x <- seq(0.42, 0.62, length.out = 60)
  rect(x[-60], 0.45, x[-1], 0.85, col = rate_colour(2^seq(-1.3, 1.3, length.out = 59)), border = NA)
  text(c(0.42, 0.52, 0.62), 0.45, c("0.4x", "1x", "2.5x"), pos = 1, cex = 0.8, col = "#444444")
  text(0.41, 0.65, "branch rate relative to the mean", pos = 2, cex = 0.85, col = "#444444")
}

tanglegram <- function(left, right, titles, file, by_rate = FALSE) {
  co <- cophylo(left, right, rotate = TRUE, print = FALSE)
  edge_col <- if (by_rate) {
    list(left = edge_rate_colours(co$trees[[1]], left), right = edge_rate_colours(co$trees[[2]], right))
  } else {
    list(left = rep(MITO, Nedge(left)), right = rep(RDNA, Nedge(right)))
  }
  tips <- co$trees[[1]]$tip.label
  link_col <- ifelse(tips %in% moved, MOVED, ifelse(tips %in% outgroups, OUTGROUP, "#BBBBBB"))
  for (i in 1:2) co$trees[[i]]$tip.label <- pretty_names(co$trees[[i]]$tip.label)
  co$assoc[] <- pretty_names(co$assoc)

  png(file, width = 2900, height = if (by_rate) 2050 else 1900, res = 220)
  if (by_rate) layout(matrix(1:2), heights = c(12, 1))
  par(mar = rep(0.5, 4))
  plot(co, link.type = "curved", link.lwd = 2.2, link.lty = "solid", link.col = link_col,
       edge.col = edge_col, lwd = 2.4, fsize = 0.95, part = 0.38)
  for (side in c("left", "right")) {
    t <- co$trees[[if (side == "left") 1 else 2]]
    nodelabels.cophylo(weak(t$node.label, 0.95), which = side, frame = "none", cex = 0.85,
                       adj = if (side == "left") c(1.1, -0.4) else c(-0.1, -0.4), col = "#444444")
  }
  mtext(titles[1], side = 3, adj = 0.02, line = -1.5, col = MITO, cex = 1.3, font = 2)
  mtext(titles[2], side = 3, adj = 0.98, line = -1.5, col = RDNA, cex = 1.3, font = 2)
  if (by_rate) rate_legend()
  invisible(dev.off())
}

tanglegram(rooted(trees$mito_MrBayes), rooted(trees$rDNA_MrBayes),
           c("Mito (MrBayes)", "rDNA (MrBayes)"), "figures/mrbayes_tanglegram.png")
# BEAST trees keep the root found by the clock (Lampyridae | outgroups was constrained)
tanglegram(ladderize(trees$mito_BEAST, right = FALSE), ladderize(trees$rDNA_BEAST, right = FALSE),
           c("Mito (BEAST, relaxed clock)", "rDNA (BEAST, relaxed clock)"),
           "figures/beast_tanglegram.png", by_rate = TRUE)
cat("saved figures/ml_trees.png, mrbayes_tanglegram.png, beast_tanglegram.png\n")
