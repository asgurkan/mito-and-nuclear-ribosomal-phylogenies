#!/usr/bin/env bash
# Bayesian trees without a clock.  MrBayes 3.2.7a.
#
# analyses/mrbayes/*.nex hold the alignment and a MRBAYES block with all settings:
#   mito: the 12 IQ-TREE subsets (11 x GTR+I+G, 1 x HKY+G), parameters unlinked,
#         rates variable between subsets; 2 runs x 4 chains, 2M generations, temp 0.05
#   rDNA: GTR+I+G, 1 partition; 2 runs x 4 chains, stopped when ASDSF < 0.01 (280k generations)
# Both: 25 % burn-in, all-compatible consensus.
set -euo pipefail
mkdir -p work/mrbayes
cp analyses/mrbayes/mito.nex analyses/mrbayes/rdna.nex work/mrbayes/
cd work/mrbayes

mb mito.nex > mito.log      # about 23 h
mb rdna.nex > rdna.log      # about 1 h

cp mito.nex.con.tre ../../results/trees/mito_mrbayes.con.tre
cp rdna.nex.con.tre ../../results/trees/rdna_mrbayes.con.tre
