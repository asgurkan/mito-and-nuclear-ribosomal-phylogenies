"""Reduce the MrBayes and BEAST output (~250 MB) to three small tables.

    results/mcmc/traces.tsv       log likelihood, log posterior and tree length of every
                                  sample (BEAST: every 5th sample) of both runs
    results/mcmc/asdsf.tsv        ASDSF between the two runs along the chain (topology)
    results/mcmc/convergence.tsv  ESS of each run and PSRF after burn-in

Burn-in: 25 % for MrBayes (its default), 10 % for BEAST.
ASDSF: MrBayes' own value from the .mcmc file. For BEAST it is computed here the same
way: unrooted splits seen in >= 10 % of the trees of either run, recomputed every 100
samples on the trees so far, minus their first 10 %.

Expects the run folders written by 07_mrbayes.sh and 08_beast.sh:
    work/mrbayes/{mito,rdna}.nex.run{1,2}.p, .run{1,2}.t, .mcmc
    work/beast/{mito,rdna}{1,2}/*.log, *.trees

usage: python scripts/09_summarise_mcmc.py
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

MRBAYES, BEAST, OUT = Path("work/mrbayes"), Path("work/beast"), Path("results/mcmc")
MARKERS = ["mito", "rdna"]
BURNIN = {"MrBayes": 0.25, "BEAST": 0.10}
COLUMNS = ["log_likelihood", "log_posterior", "tree_length"]


# ------------------------------------------------------------------ reading the runs
def mrbayes_runs(marker):
    runs = []
    for i in (1, 2):
        p = pd.read_csv(MRBAYES / f"{marker}.nex.run{i}.p", sep="\t", skiprows=1)
        tree_length = p.filter(regex=r"^TL").iloc[:, 0]          # "TL" or "TL{all}"
        runs.append(pd.DataFrame({"step": p["Gen"], "log_likelihood": p["LnL"],
                                  "log_posterior": p["LnL"] + p["LnPr"],
                                  "tree_length": tree_length}))
    return runs


def beast_runs(marker):
    runs = []
    for i in (1, 2):
        log = pd.read_csv(next((BEAST / f"{marker}{i}").glob("*.log")), sep="\t", comment="#")
        runs.append(pd.DataFrame({"step": log["Sample"], "log_likelihood": log["likelihood"],
                                  "log_posterior": log["posterior"],
                                  "tree_length": log["Tree.treeLength"]}))
    return runs


def after_burnin(run, program):
    return run[run["step"] > BURNIN[program] * run["step"].iloc[-1]]


# ------------------------------------------------------------------ statistics
def ess(x):
    """Effective sample size (Geyer's initial positive sequence of autocorrelations)."""
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf /= acf[0]
    pairs = acf[:n - 1:2] + acf[1:n:2]
    first_negative = np.argmax(pairs <= 0) if (pairs <= 0).any() else len(pairs)
    tau = max(2 * pairs[:first_negative].sum() - 1, 1)
    return n / tau


def psrf(a, b):
    """Gelman-Rubin potential scale reduction factor of two runs."""
    n = min(len(a), len(b))
    x = np.vstack([np.asarray(a)[:n], np.asarray(b)[:n]])
    within = x.var(axis=1, ddof=1).mean()
    between = n * x.mean(axis=1).var(ddof=1)
    return np.sqrt(((n - 1) / n * within + between / n) / within)


# ------------------------------------------------------------------ BEAST topology
def tree_splits(path):
    """Non-trivial unrooted splits of every tree in a BEAST .trees file, as bit masks."""
    trees, n_tips = [], 0
    for line in open(path):
        if re.match(r"\s+\d+ \S+[,;]?$", line):                  # Translate block
            n_tips += 1
        elif line.startswith("tree "):
            newick = re.sub(r"\[[^]]*\]|:[0-9.eE+-]+", "", line.split("=", 1)[1])
            trees.append(clades(newick.strip().rstrip(";")))
    full = (1 << n_tips) - 1
    unrooted = []
    for masks in trees:
        # each split is stored as the side without tip 1; drop single tips and their complements
        sides = {m if not m & 1 else full ^ m for m in masks}
        unrooted.append({s for s in sides if 1 < bin(s).count("1") < n_tips - 1})
    return unrooted


def clades(newick):
    """Bit masks of all clades of a Newick string with integer tip labels."""
    stack, masks = [0], []
    for token in re.findall(r"\(|\)|,|\d+", newick):
        if token == "(":
            stack.append(0)
        elif token == ")":
            m = stack.pop()
            masks.append(m)
            stack[-1] |= m
        elif token != ",":
            stack[-1] |= 1 << (int(token) - 1)
    return masks


def asdsf_curve(run1, run2, every=100):
    splits = sorted(set().union(*run1, *run2))
    col = {s: j for j, s in enumerate(splits)}

    def cumulative(run):
        m = np.zeros((len(run) + 1, len(splits)))
        for i, tree in enumerate(run, 1):
            m[i, [col[s] for s in tree]] = 1
        return m.cumsum(axis=0)

    c1, c2 = cumulative(run1), cumulative(run2)
    rows = []
    for k in range(every, min(len(run1), len(run2)) + 1, every):
        start = int(BURNIN["BEAST"] * k)
        f1 = (c1[k] - c1[start]) / (k - start)
        f2 = (c2[k] - c2[start]) / (k - start)
        keep = np.maximum(f1, f2) >= 0.10
        rows.append((k, np.mean(np.abs(f1 - f2)[keep]) / np.sqrt(2)))
    return rows


def beast_asdsf(marker, sample_every):
    runs = [tree_splits(next((BEAST / f"{marker}{i}").glob("*.trees"))) for i in (1, 2)]
    return pd.DataFrame([("BEAST", marker, (k - 1) * sample_every, v)
                         for k, v in asdsf_curve(*runs)],
                        columns=["program", "marker", "step", "asdsf"])


def mrbayes_asdsf(marker):
    mcmc = pd.read_csv(MRBAYES / f"{marker}.nex.mcmc", sep="\t", comment="[")
    return pd.DataFrame({"program": "MrBayes", "marker": marker,
                         "step": mcmc["Gen"], "asdsf": mcmc["AvgStdDev(s)"]})


# ------------------------------------------------------------------ main
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    traces, asdsf, convergence = [], [], []
    for program, read in [("MrBayes", mrbayes_runs), ("BEAST", beast_runs)]:
        for marker in MARKERS:
            print(program, marker)
            runs = read(marker)
            thin = 5 if program == "BEAST" else 1
            for i, run in enumerate(runs, 1):
                traces.append(run.iloc[::thin].assign(program=program, marker=marker, run=i))
            kept = [after_burnin(run, program) for run in runs]
            for col in COLUMNS:
                convergence.append(dict(program=program, marker=marker, parameter=col,
                                        ess_run1=ess(kept[0][col]), ess_run2=ess(kept[1][col]),
                                        psrf=psrf(kept[0][col], kept[1][col])))
            if program == "MrBayes":
                asdsf.append(mrbayes_asdsf(marker))
            else:
                asdsf.append(beast_asdsf(marker, runs[0]["step"].iloc[1]))

    traces = pd.concat(traces)[["program", "marker", "run", "step"] + COLUMNS]
    traces.to_csv(OUT / "traces.tsv", sep="\t", index=False, float_format="%.8g")
    pd.concat(asdsf).to_csv(OUT / "asdsf.tsv", sep="\t", index=False, float_format="%.5g")
    convergence = pd.DataFrame(convergence)
    convergence.to_csv(OUT / "convergence.tsv", sep="\t", index=False, float_format="%.4g")
    print(convergence.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
