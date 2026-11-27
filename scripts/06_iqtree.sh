#!/usr/bin/env bash
# Maximum-likelihood trees.  IQ-TREE 2.0.7.
#
# Start: one partition per gene (rDNA) or per codon position of each gene (mito, 39).
# ModelFinder picks a model for each partition by BIC and merges similar partitions
# (MFP+MERGE, only the best 10 % of merges are tested). Support: 1000 ultrafast bootstraps.
# The seeds are the ones of the original runs (same seed + same thread count = same result).
set -euo pipefail
mkdir -p work/iqtree

iqtree2 -s data/alignments/mito.aln.fasta -p data/alignments/mito.partitions.nex \
    -m MFP+MERGE -rcluster 10 -B 1000 -T AUTO -seed 458467 --prefix work/iqtree/mito
iqtree2 -s data/alignments/rdna.aln.fasta -p data/alignments/rdna.partitions.nex \
    -m MFP+MERGE -rcluster 10 -B 1000 -T AUTO -seed 897784 --prefix work/iqtree/rdna

for m in mito rdna; do
    cp work/iqtree/$m.contree results/trees/${m}_iqtree.contree
    cp work/iqtree/$m.best_scheme.nex work/iqtree/$m.iqtree results/iqtree/
done
