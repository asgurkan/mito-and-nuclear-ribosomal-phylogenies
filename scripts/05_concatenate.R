# Concatenate the gene alignments into the two data sets used for the trees,
# and write a partition file (NEXUS charsets) for each.
#
#   mito: 13 protein-coding genes in genome order, one charset per codon position (39)
#   rDNA: 18S + 28S, one charset per gene (2)
#
# usage: Rscript scripts/05_concatenate.R
library(ape)

aln_dir <- "data/alignments"

concatenate <- function(files) {
  alns <- lapply(files, read.dna, format = "fasta")
  list(aln = do.call(cbind, c(alns, check.names = TRUE)),   # rows matched by taxon name
       len = sapply(alns, ncol))
}

charsets <- function(names, len, codon = FALSE) {
  end <- cumsum(len)
  start <- end - len + 1
  if (!codon) return(sprintf("  charset %s = %d-%d;", names, start, end))
  unlist(lapply(seq_along(names), function(i)
    sprintf("  charset %s_%d = %d-%d\\3;", names[i], 1:3, start[i] + 0:2, end[i])))
}

write_dataset <- function(name, genes, files, codon) {
  x <- concatenate(files)
  write.FASTA(x$aln, file.path(aln_dir, paste0(name, ".aln.fasta")))
  writeLines(c("#nexus", "begin sets;", charsets(genes, x$len, codon), "end;"),
             file.path(aln_dir, paste0(name, ".partitions.nex")))
  cat(sprintf("%s: %d taxa, %d sites\n", name, nrow(x$aln), ncol(x$aln)))
}

mito_genes <- c("ND2", "COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3",
                "ND5", "ND4", "ND4L", "ND6", "CYTB", "ND1")
write_dataset("mito", mito_genes,
              file.path(aln_dir, "mito", paste0(mito_genes, ".aln.fasta")), codon = TRUE)

write_dataset("rdna", c("rRNA_18S", "rRNA_28S"),
              file.path(aln_dir, c("18S.aln.fasta", "28S.aln.fasta")), codon = FALSE)
