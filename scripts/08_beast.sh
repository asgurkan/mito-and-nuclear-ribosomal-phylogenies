#!/usr/bin/env bash
# Bayesian trees with a relaxed clock.  BEAST 2.7.7 (BEAST.base 2.7.8), ORC 1.2.1, BEASTLabs 2.0.3.
#     packagemanager -add ORC          # also installs BEASTLabs
#
# analyses/beast/*_orc.xml were made in BEAUti (settings below and in project_report.pdf):
# same partitions and site models as MrBayes, optimised relaxed clock (mean rate 1),
# Yule tree prior, Lampyridae constrained to be monophyletic, 30M steps, sampled every 3000.
# Two independent runs per data set, combined after a 10 % burn-in each, then summarised as
# a maximum clade credibility tree with common-ancestor heights.
set -euo pipefail
root=$(pwd)

for m in mito rdna; do
    for seed in 1 2; do
        mkdir -p work/beast/$m$seed
        (cd work/beast/$m$seed && beast -threads 4 -seed $seed "$root/analyses/beast/${m}_orc.xml")
    done                                            # mito about 2 days per run, rDNA about 13 h

    logcombiner -b 10 -log work/beast/${m}1/*.trees -log work/beast/${m}2/*.trees \
        -o work/beast/${m}_combined.trees
    treeannotator -burnin 0 -topology MCC -height CA \
        -file work/beast/${m}_combined.trees results/trees/${m}_beast_mcc.tree
done
