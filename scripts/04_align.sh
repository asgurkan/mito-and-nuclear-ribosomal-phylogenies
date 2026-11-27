#!/usr/bin/env bash
# Align the three markers.  MAFFT 7.505, MACSE 2, Gblocks 0.91b.
# Run from the repository root after 02_download_sequences.py and 03_trim_28S.py.
# Every alignment was checked by eye in Jalview afterwards; only 28S was trimmed.
set -euo pipefail
mkdir -p work/macse data/alignments/mito

# 18S: L-INS-i, one conserved region with free ends
mafft --localpair --maxiterate 1000 data/sequences/18S.fasta > data/alignments/18S.aln.fasta

# 28S: E-INS-i for the 23 complete sequences (conserved blocks separated by long
# unalignable regions), then the 2 partial ones added without changing the length
mafft --genafpair --ep 0 --maxiterate 1000 work/28S_full.fasta > work/28S_full.aln.fasta
mafft --addfragments work/28S_frag.fasta --multipair --keeplength work/28S_full.aln.fasta \
    > work/28S.aln.fasta

# 28S: drop poorly aligned blocks (Gblocks always exits with status 1)
Gblocks work/28S.aln.fasta -t=d -b1=13 -b2=21 -b3=8 -b4=10 -b5=h -s=y -p=n -e=-gbd || true
mv work/28S.aln.fasta-gbd data/alignments/28S.aln.fasta

# mito: codon-aware alignment of each gene with the invertebrate mitochondrial code (5).
# On export, final stop codons and frameshifts become gaps and internal stops NNN.
for f in data/sequences/mito/*.fasta; do
    gene=$(basename "$f" .fasta)
    macse -prog alignSequences -seq "$f" -gc_def 5 \
        -out_NT work/macse/${gene}_NT.fasta -out_AA work/macse/${gene}_AA.fasta
    macse -prog exportAlignment -align work/macse/${gene}_NT.fasta -gc_def 5 \
        -codonForFinalStop --- -codonForInternalStop NNN \
        -codonForInternalFS --- -charForRemainingFS - \
        -out_NT data/alignments/mito/${gene}.aln.fasta -out_AA work/macse/${gene}.aa.fasta
done
