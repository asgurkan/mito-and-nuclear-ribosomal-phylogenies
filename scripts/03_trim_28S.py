"""Cut every 28S sequence at the conserved 3' end of the gene.

Many GenBank 28S annotations run on into the next spacer (up to 3.2 kb in
Diaphanes citrinus). That part is not homologous between taxa, so it is removed
before alignment. The gene end is found by its conserved last 32 bases,
allowing up to 4 mismatches.

Sequences without the motif are the two partial 28S fragments (Lampyris,
Chauliognathus). They are written to a separate file and added to the
alignment of the complete sequences afterwards (scripts/04_align.sh).

Usage:
    python scripts/03_trim_28S.py      # -> work/28S_full.fasta, work/28S_frag.fasta
"""
from pathlib import Path

from Bio import SeqIO

SOURCE = Path("data/sequences/28S.fasta")
WORK = Path("work")
GENE_END = "GTAGACGACTTACGTACTTGGCAGGGCGTTGT"
MAX_MISMATCHES = 4


def gene_end(seq):
    """Position right after the best match of GENE_END, or None if there is no match."""
    best, best_mm = None, MAX_MISMATCHES + 1
    for i in range(len(seq) - len(GENE_END) + 1):
        mm = sum(a != b for a, b in zip(seq[i:i + len(GENE_END)], GENE_END))
        if mm < best_mm:
            best, best_mm = i + len(GENE_END), mm
    return best


def main():
    WORK.mkdir(exist_ok=True)
    full, frag = [], []
    for rec in SeqIO.parse(SOURCE, "fasta"):
        seq = str(rec.seq).upper()
        end = gene_end(seq)
        if end:
            full.append((rec.id, seq[:end]))
            print(f"{rec.id:28s} {len(seq):5d} -> {end:5d} bp")
        else:
            frag.append((rec.id, seq))
            print(f"{rec.id:28s} {len(seq):5d} bp, partial: added later as a fragment")

    for name, entries in [("28S_full.fasta", full), ("28S_frag.fasta", frag)]:
        with open(WORK / name, "w") as f:
            f.writelines(f">{taxon}\n{seq}\n" for taxon, seq in entries)


if __name__ == "__main__":
    main()
