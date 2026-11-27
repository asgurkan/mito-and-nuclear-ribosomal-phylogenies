# Two markers, one firefly tree?

Mitochondrial vs nuclear ribosomal phylogeny of fireflies (Lampyridae).
Course project, Phylogenetics practical, LMU Munich, winter 2026/27.

Do a fast-evolving mitochondrial marker and a slow nuclear marker give the same tree
for the same species? For 25 beetles (21 Lampyridae, 4 outgroups) we built trees from

- **mito**: the 13 mitochondrial protein-coding genes (11,259 sites), and
- **rDNA**: nuclear 18S + 28S ribosomal RNA genes (5,809 sites),

each with three methods: maximum likelihood (IQ-TREE), Bayesian inference (MrBayes) and
Bayesian inference with a relaxed clock (BEAST 2), and compared the six trees.

## Main results

**The marker matters more than the method.** Trees from the same marker differ in 0–4
splits (RF 0–8 of 44); trees from different markers differ in 4–6 splits (RF 8–12).
The mito MrBayes and BEAST trees are identical.

![Robinson-Foulds distances](figures/rf_distances.png)

**Mito carries far more signal, but it is saturated.** 54 % of mito columns are
parsimony-informative against 17 % for rDNA, and the mito ML tree is 47 times longer
(47.5 vs 1.01 substitutions per site). Mito is also strongly AT-rich (GC 24 % vs 56 %).

![Alignment statistics](figures/alignment_stats.png)

**Where the markers agree.** All six trees recover Lampyridae (mito ML: UFBoot 70; all
others 100 / PP 1.0), *Photinus*, *Vesta* + *Pristolycus*, and *Diaphanes citrinus* +
*Pyrocoelia* (UFBoot 90 mito / 100 rDNA, PP 1.0), so *Diaphanes* is not monophyletic.

**Where they disagree** (magenta in the figures):

- *Drilaster* is the first branch of Lampyridae in the mito trees. In the rDNA trees it
  groups with *Stenocladius*, *Lamprigera* and the *Abscondita*–*Pygoluciola* clade.
- *Lucidina* is sister to *Photinus* in rDNA (UFBoot 100, PP 1.0), but not in the mito
  ML tree.
- *Aquatica* and *Curtos* shift within the clade of *Abscondita*, *Pygoluciola*,
  *Vesta* and *Pristolycus*.
- The outgroups are arranged differently.

Several conflicts sit on short, weakly supported branches next to long mito branches
(*Lamprigera*, *Stenocladius*, *Lucidina*). This may come from saturation or
long-branch effects rather than real discordance between the two genomes.

![ML trees](figures/ml_trees.png)
![MrBayes, mito vs rDNA](figures/mrbayes_tanglegram.png)

**Convergence.** Both MrBayes runs of each marker reached the same topology
(ASDSF 0.004 mito, 0.009 rDNA), but the mito tree length was still rising at the end
(ESS 7): its topology can be used, its branch lengths cannot.

![MrBayes traces](figures/mrbayes_traces.png)

BEAST with a relaxed clock converged well for rDNA (ESS > 1,600). The two mito runs
agree on every clade (ASDSF 0.002), but tree length and posterior still mix slowly
(ESS 22 and 48).

![BEAST traces](figures/beast_traces.png)

**Branch rates.** In the BEAST trees *Lamprigera* evolves fast in both markers, while
*Drilaster* is the slowest mito branch but one of the fastest rDNA branches.

![BEAST, mito vs rDNA](figures/beast_tanglegram.png)

The analyses have no fossil calibration, so all node heights are relative
(substitutions per site), not ages.

## Repository layout

```
data/
  taxa.tsv                 25 taxa with their GenBank accessions
  sequences/               downloaded sequences, one FASTA per gene
  alignments/              per-gene alignments, the two concatenated data sets,
                           and their partition files
analyses/
  mrbayes/                 MrBayes input (alignment + MRBAYES block)
  beast/                   BEAST 2 XML files, as run
scripts/                   numbered pipeline steps, figure scripts (fig_*)
results/
  trees/                   the six summary trees
  iqtree/                  IQ-TREE reports and partition schemes
  mcmc/                    traces, ASDSF and ESS / PSRF of all MCMC runs
  alignment_stats.tsv      site statistics of the alignments
  rf_distances.tsv         Robinson-Foulds distances between the trees
figures/
project_report.pdf         project report: methods, results, interpretation
```

## Reproducing the results

The figures and tables can be rebuilt from this repository in under a minute:

```bash
conda env create -f environment.yml
conda activate lampyridae
Rscript scripts/10_compare_trees.R
Rscript scripts/fig_alignments.R
python scripts/fig_traces.py
python scripts/fig_distances.py
Rscript scripts/fig_trees.R
```

The full analysis, from GenBank to trees, runs in this order from the repository root.
Steps 04 and 06–08 need the programs below; their intermediate files go to `work/`, which is
not tracked. The parameters of every step are in the scripts and in `analyses/`.

| Step | Program | Version |
|---|---|---|
| Alignment | MAFFT, MACSE, Gblocks | 7.505, 2.x, 0.91b |
| ML trees | IQ-TREE | 2.0.7 |
| Bayesian trees | MrBayes | 3.2.7a |
| Clock trees | BEAST 2 with ORC 1.2.1 and BEASTLabs 2.0.3 | 2.7.7 (BEAST.base 2.7.8) |

| Step | Script | Output | Run time |
|---|---|---|---|
| Find species with all three markers | `01_find_candidates.py` | list for manual curation → `data/taxa.tsv` | minutes |
| Download sequences | `02_download_sequences.py` | `data/sequences/` | minutes |
| Cut 28S at the gene end | `03_trim_28S.py` | `work/28S_*.fasta` | seconds |
| Align (MAFFT, MACSE, Gblocks) | `04_align.sh` | `data/alignments/` | minutes |
| Concatenate, write partitions | `05_concatenate.R` | `data/alignments/` | seconds |
| ML trees (IQ-TREE) | `06_iqtree.sh` | `results/trees/*_iqtree.contree` | ~1 h |
| Bayesian trees (MrBayes) | `07_mrbayes.sh` | `results/trees/*_mrbayes.con.tre` | ~1 day |
| Clock trees (BEAST 2) | `08_beast.sh` | `results/trees/*_beast_mcc.tree` | ~2 days |
| Summarise the MCMC runs | `09_summarise_mcmc.py` | `results/mcmc/` | seconds |

`01` and `02` need an email address for NCBI (`export NCBI_EMAIL=...`).
The MCMC analyses are stochastic: a rerun gives the same trees and supports within
MCMC error, not identical numbers.
