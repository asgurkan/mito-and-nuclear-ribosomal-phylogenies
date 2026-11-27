# Site statistics of the alignments: how much signal each marker carries.
#
# A column counts as constant if all taxa share one base, as parsimony-informative if at
# least two bases occur in at least two taxa each, and as a singleton otherwise (gaps and
# ambiguous bases ignored, as in IQ-TREE). GC content is over unambiguous bases only.
#
# usage: Rscript scripts/fig_alignments.R
# output: results/alignment_stats.tsv, figures/alignment_stats.png
suppressMessages({library(ape); library(ggplot2)})

MITO <- "#C77700"; RDNA <- "#1F7A8C"; INK <- "#1B2430"; GREY <- "#5f6b7a"; LIGHT <- "#e4e6ea"

site_type <- function(column) {
  counts <- table(column[column %in% c("a", "c", "g", "t")])
  if (length(counts) <= 1) "constant"
  else if (sum(counts >= 2) >= 2) "parsimony_informative"
  else "singleton"
}

site_stats <- function(name, file) {
  aln <- read.dna(file, format = "fasta", as.character = TRUE)
  types <- table(factor(apply(aln, 2, site_type),
                        levels = c("constant", "parsimony_informative", "singleton")))
  bases <- table(factor(aln, levels = c("a", "c", "g", "t")))
  data.frame(alignment = name, taxa = nrow(aln), sites = ncol(aln), as.list(types),
             site_patterns = nrow(unique(t(aln))),
             gc_percent = round(100 * sum(bases[c("g", "c")]) / sum(bases), 1))
}

files <- c("18S" = "18S", "28S" = "28S", rDNA = "rdna", mito = "mito")
stats <- do.call(rbind, Map(site_stats, names(files),
                            file.path("data/alignments", paste0(files, ".aln.fasta"))))
write.table(stats, "results/alignment_stats.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(stats, row.names = FALSE)

# ---- figure: mito and rDNA, every value as a percentage ----
two <- stats[match(c("mito", "rDNA"), stats$alignment), ]
long <- data.frame(
  marker = rep(two$alignment, 4),
  measure = rep(c("constant", "parsimony-\ninformative", "singleton", "GC"), each = 2),
  panel = rep(c("Alignment columns", "Base composition"), c(6, 2)),
  percent = c(100 * c(two$constant, two$parsimony_informative, two$singleton) / two$sites,
              two$gc_percent))
sites <- formatC(two$sites, format = "d", big.mark = ",")
long$marker <- factor(long$marker, levels = c("mito", "rDNA"),
                      labels = sprintf("%s (%s sites)", two$alignment, sites))
long$measure <- factor(long$measure, levels = unique(long$measure))

plot <- ggplot(long, aes(measure, percent, fill = marker)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = sprintf(ifelse(panel == "Base composition", "%.1f%%", "%.0f%%"), percent)),
            position = position_dodge(width = 0.8), vjust = -0.5, size = 3.6, colour = INK) +
  facet_grid(~panel, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(MITO, RDNA), name = NULL) +
  scale_y_continuous(limits = c(0, 85), breaks = seq(0, 80, 20), expand = c(0, 0)) +
  labs(x = NULL, y = "% of alignment columns / bases") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = LIGHT),
        axis.line.x = element_line(colour = GREY), axis.text = element_text(colour = GREY),
        axis.title = element_text(colour = GREY),
        strip.text = element_text(face = "bold", hjust = 0, size = 14, colour = INK),
        legend.position = "top", legend.justification = "left",
        panel.spacing = unit(2, "lines"), plot.background = element_rect(fill = "white", colour = NA))

ggsave("figures/alignment_stats.png", plot, width = 9, height = 4.6, dpi = 200)
cat("saved figures/alignment_stats.png\n")
