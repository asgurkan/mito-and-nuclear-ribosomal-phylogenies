# Parameters of every step

Everything needed to repeat the analysis: software, settings and seeds, in pipeline order.
All commands run from the repository root. Steps that need a phylogenetics program
(alignment, IQ-TREE, MrBayes, BEAST) are written as scripts in `scripts/` with the exact
settings; their large outputs are not part of the repository, but the summary trees they produced
are in `results/trees/`.

## Software

| Step | Program | Version |
|---|---|---|
| Sequence retrieval | Biopython (Entrez) | 1.85 |
| Alignment | MAFFT | 7.505 |
| | MACSE | 2.x |
| | Gblocks | 0.91b |
| ML trees | IQ-TREE | 2.0.7 |
| Bayesian trees | MrBayes | 3.2.7a |
| Clock trees | BEAST 2 (BEAUti, LogCombiner, TreeAnnotator) | 2.7.7, BEAST.base 2.7.8 |
| | ORC and BEASTLabs packages | 1.2.1, 2.0.3 |
| Analysis and figures | Python 3.11 (pandas, matplotlib), R 4 (ape, ggplot2, phangorn, phytools, treeio) | `environment.yml` |

## 1. Taxa and sequences

25 species with all three markers in GenBank: 21 Lampyridae and four outgroups
(Rhagophthalmidae, Sinopyrophoridae, Elateridae, Cantharidae). *Chauliognathus opacus*
(Cantharidae) roots the trees.

| Script | Setting |
|---|---|
| `01_find_candidates.py` | NCBI nuccore, one search per family (Lampyridae, Elateridae, Cantharidae) and marker. Mitogenome: `mitochondrion[Filter] AND 10000:25000[SLEN]`. 18S and 28S: title contains 18S / 28S or "small / large subunit ribosomal RNA", length 300–25,000 bp. Species found for all three markers are listed. |
| manual curation | "sp." records from different specimens and records mislabelled as 18S/28S (COI, genome scaffolds) were removed. The chosen records are in `data/taxa.tsv`. For *Melanotus villosus*, 18S and 28S are regions of the genome assembly GCA_963082815.1 (`ACCESSION:START-END:STRAND`). |
| `02_download_sequences.py` | Mitochondrial genes: CDS identified by their product name (13 genes). 18S / 28S: the rRNA feature (the longest, if several), or the given region. |
| `03_trim_28S.py` | Each 28S sequence cut after the best match (≤ 4 mismatches) of the gene end `GTAGACGACTTACGTACTTGGCAGGGCGTTGT`. Sequences without a match (*Lampyris*, *Chauliognathus*, partial) are kept apart as fragments. |

## 2. Alignment (`04_align.sh`, `05_concatenate.R`)

| Marker | Method | Settings |
|---|---|---|
| 18S | MAFFT L-INS-i | `--localpair --maxiterate 1000` |
| 28S | MAFFT E-INS-i for the 23 complete sequences, then the 2 fragments added | `--genafpair --ep 0 --maxiterate 1000`; `--addfragments --multipair --keeplength` |
| 28S trimming | Gblocks | `-t=d -b1=13 -b2=21 -b3=8 -b4=10 -b5=h` |
| mito genes | MACSE, codon-aware, invertebrate mitochondrial code | `-gc_def 5`; export: final stop `---`, internal stop `NNN`, frameshift `---`, remaining frameshift `-` |

All alignments were checked by eye in Jalview; only 28S was trimmed. Genes are concatenated by
`05_concatenate.R`:

| Data set | File | Sites | Starting partitions |
|---|---|---:|---|
| mito | `data/alignments/mito.aln.fasta` | 11,259 | 39: codon positions 1, 2, 3 of each gene |
| rDNA | `data/alignments/rdna.aln.fasta` | 5,809 | 2: 18S (2,216 sites), 28S (3,593 sites) |

Gene order in the mito matrix: ND2, COX1, COX2, ATP8, ATP6, COX3, ND3, ND5, ND4, ND4L, ND6,
CYTB, ND1.

## 3. Maximum likelihood (`06_iqtree.sh`)

```bash
iqtree2 -s data/alignments/mito.aln.fasta -p data/alignments/mito.partitions.nex \
    -m MFP+MERGE -rcluster 10 -B 1000 -T AUTO -seed 458467
iqtree2 -s data/alignments/rdna.aln.fasta -p data/alignments/rdna.partitions.nex \
    -m MFP+MERGE -rcluster 10 -B 1000 -T AUTO -seed 897784
```

Partitions share branch lengths up to a rate factor (the default for `-p`). ModelFinder chooses a
model per partition by BIC and merges partitions with similar models (only the best 10 % of
merges are tested). Support: 1000 ultrafast bootstraps (UFBoot). Result
(`results/iqtree/*.best_scheme.nex`):

- **mito:** 12 subsets. Codon positions 1, 2 and 3 stay apart; genes are merged within a
  position. Models: TIM2+F+R3, TVM+F+I+G4 (two subsets), TPM2+F+R4, GTR+F+I+G4 (three subsets),
  TPM3+F+I+G4, K3Pu+F+I+G4, TN+F+I+G4 and HKY+F+G4 (ND4L third positions).
- **rDNA:** 18S and 28S merged into one subset, TIM3+F+R3.

## 4. MrBayes (`07_mrbayes.sh`)

`analyses/mrbayes/*.nex` contain the alignment (`ape::write.nexus.data`) and the MRBAYES block.
MrBayes has fewer models than IQ-TREE, so each IQ-TREE model was replaced by the closest more
general one: GTR-family models → `nst=6`, HKY → `nst=2`; FreeRate or +I+G → `rates=invgamma`,
+G → `rates=gamma`.

| | mito | rDNA |
|---|---|---|
| Partitions | the 12 IQ-TREE subsets (`s1`–`s12`) | 1 |
| Model | subsets 1–11 `nst=6 rates=invgamma ploidy=haploid`; subset 12 `nst=2 rates=gamma ploidy=haploid`; `prset ratepr=variable`; state frequencies, rate matrix, shape and p-inv unlinked | `nst=6 rates=invgamma` |
| Chains | 2 runs × 4 chains, `temp=0.05`, `samplefreq=1000`, `printfreq=diagnfreq=10000` | 2 runs × 4 chains, default `temp=0.1`, same sampling |
| Length | `ngen=2000000`, `stoprule=no`, `checkpoint=yes checkfreq=100000` | `ngen=10000000` with `stoprule=yes stopval=0.01`: stopped at 280,000 generations |
| Summary | `sump` and `sumt` with 25 % burn-in, `contype=allcompat` | same |

Outgroup for display: *Chauliognathus opacus* (`outgroup` command).

## 5. BEAST 2 (`08_beast.sh`)

The XML files in `analyses/beast/` were built in BEAUti and run as they are. BEAST 2 has only
JC69, HKY, TN93 and GTR, so the IQ-TREE models were approximated by GTR+I+G as in MrBayes
(HKY+G for subset 12).

| Setting | mito | rDNA |
|---|---|---|
| Partitions | 12 (the IQ-TREE subsets); tree and clock linked, site models unlinked | 1 |
| Site model | subsets 1–11: GTR (rate CT fixed at 1, other five estimated), frequencies estimated, Gamma 4 categories (shape estimated), proportion invariant 0.1 (estimated); subset 12: HKY (kappa estimated), frequencies estimated, Gamma 4, no invariant sites | GTR, frequencies estimated, Gamma 4, proportion invariant 0.1 (estimated) |
| Relative rates | estimated, site-weighted mean fixed at 1 (see below) | fixed at 1 |
| Clock | Optimised Relaxed Clock (ORC): one lognormal rate per branch, mean 1 (in real space), clock rate fixed at 1 | same |
| Clock prior | ORCsigma ~ Gamma(shape 0.5396, scale 0.3819): mean 0.21, 95 % quantile 0.77 (BEAUti default Gamma(5, 0.05), 95 % quantile 0.46) | same |
| Tree prior | Yule; birth rate Uniform(0, ∞) | same |
| Topology constraint | `Lampyridae`: the 21 ingroup taxa, monophyletic, no age | same |
| Other priors | BEAUti defaults: GTR rates Gamma(0.05, 10) (AG: Gamma(0.05, 20)); frequencies Dirichlet(4, 4, 4, 4); gamma shape Exponential(1); proportion invariant Uniform(0, 1); kappa LogNormal(1, 1.25) | same |
| MCMC | 30,000,000 steps; state stored every 100,000; trace and tree log every 3,000 (10,001 samples); 2 runs, seeds 1 and 2, `-threads 4` | same, `-threads 2` in the original runs |
| Calibration | none: branch lengths and heights in substitutions per site | same |
| Summary | LogCombiner `-b 10` on each run (18,002 trees), TreeAnnotator `-burnin 0 -topology MCC -height CA` | same |

Notes:

- **Fixed mean of the relative rates (mito).** With the clock rate fixed at 1 and no
  calibration, the 12 relative rates must have a site-weighted mean of 1, otherwise rate and tree
  height trade off freely. BEAUti 2.7 does not write this, so the XML was edited: the 12
  `MutationRatePrior` priors, the 12 `mutationRateScaler` operators and the rates inside the
  AVMN operators were removed, and one `FixMeanMutationRatesOperator` (BactrianDeltaExchange,
  delta 0.75, weight 2) was added with the site counts as weights: 568, 568, 1141, 1004, 1727,
  891, 723, 263, 1458, 1458, 1362, 96 (total 11,259). BEAUti removes this operator whenever a
  file is re-saved, so the edit has to be repeated after every re-save.
- **Monophyly constraint.** Without a calibration, a clock model also places the root, at the
  position where the rates fit best. In earlier runs with a random local clock (not included here)
  the root fell inside Lampyridae and the mito local clock froze: rate-shift moves were accepted
  82 and 128 times in 3.9 million proposals in the two runs. The relaxed clock with the Lampyridae
  constraint solved both problems; the constraint puts the root between Lampyridae and the
  outgroups, as in both ML trees.
- **ORCsigma prior.** A wider prior than the default leaves room for large rate differences
  between families.

## 6. Convergence (`09_summarise_mcmc.py`)

| Quantity | Definition |
|---|---|
| Burn-in | MrBayes 25 %, BEAST 10 % of the run |
| Traces | log likelihood, log posterior (MrBayes: LnL + LnPr), tree length; `traces.tsv` keeps every sample of MrBayes and every 5th sample of BEAST |
| ESS | Geyer's initial positive sequence of the autocorrelation, per run, after burn-in; the figures show the smaller run |
| PSRF | Gelman-Rubin, two runs, after burn-in |
| ASDSF | splits with frequency ≥ 0.10 in either run. MrBayes: value of its `.mcmc` file (every 10,000 generations). BEAST: computed from the `.trees` files every 100 samples on the trees so far minus their first 10 % |

## 7. Tree comparison (`10_compare_trees.R`)

Robinson-Foulds distance (`phangorn::RF.dist`) between the six summary trees (ML UFBoot
consensus, MrBayes all-compatible consensus, BEAST MCC), unrooted. All six trees are fully
resolved with 22 non-trivial splits, so the maximum distance is 2 × (25 − 3) = 44; the normalized
distance is RF / 44. In the figures, ML and MrBayes trees are rooted on *Chauliognathus opacus*
(`ape::root(..., resolve.root = TRUE, edgelabel = TRUE)`, so that support values move with their
branch); the BEAST trees keep their clock root. Tanglegrams: `phytools::cophylo`, nodes rotated to
minimise crossing lines; support labels below 0.95 (PP) or 95 (UFBoot) are written.
