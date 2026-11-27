"""Download the records in data/taxa.tsv and write one FASTA file per marker.

    data/sequences/mito/<GENE>.fasta   the 13 mitochondrial protein-coding genes
    data/sequences/18S.fasta           18S, cut out of the record by its rRNA feature
    data/sequences/28S.fasta           28S, cut out of the record by its rRNA feature

An rDNA cell may also give a region, ACCESSION:START-END:STRAND (1-based), for
genes taken from unannotated genome scaffolds. GenBank records are cached in
data/sequences/genbank/, so a second run does not download anything.
FASTA headers are the taxon names of the table.

Usage:
    export NCBI_EMAIL=you@example.org
    python scripts/02_download_sequences.py
"""
import csv
import os
import re
from pathlib import Path

from Bio import Entrez, SeqIO

Entrez.email = os.environ.get("NCBI_EMAIL", "")

TABLE = Path("data/taxa.tsv")
OUT = Path("data/sequences")
CACHE = OUT / "genbank"

# gene names differ between records (COX1 / cox1 / COI), so CDS are matched by product
GENES = {
    "atp synthase f0 subunit 6": "ATP6", "atp synthase f0 subunit 8": "ATP8",
    "cytochrome c oxidase subunit 1": "COX1", "cytochrome c oxidase subunit i": "COX1",
    "cytochrome c oxidase subunit 2": "COX2", "cytochrome c oxidase subunit ii": "COX2",
    "cytochrome c oxidase subunit 3": "COX3", "cytochrome c oxidase subunit iii": "COX3",
    "cytochrome b": "CYTB",
    "nadh dehydrogenase subunit 1": "ND1", "nadh dehydrogenase subunit 2": "ND2",
    "nadh dehydrogenase subunit 3": "ND3", "nadh dehydrogenase subunit 4": "ND4",
    "nadh dehydrogenase subunit 4l": "ND4L", "nadh dehydrogenase subunit 5": "ND5",
    "nadh dehydrogenase subunit 6": "ND6",
}
RRNA = {"18S": ("ssu_18S", r"18S|small subunit"), "28S": ("lsu_28S", r"28S|large subunit")}
REGION = re.compile(r"(?P<acc>[^:]+):(?P<start>\d+)-(?P<end>\d+):(?P<strand>[+-])$")


def fetch(accession):
    """GenBank record of one accession, from the cache or from NCBI."""
    path = CACHE / f"{accession}.gb"
    if not path.exists():
        if not Entrez.email:
            raise SystemExit("Set NCBI_EMAIL first.")
        handle = Entrez.efetch(db="nuccore", id=accession, rettype="gbwithparts", retmode="text")
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_text(handle.read())
    return SeqIO.read(path, "genbank")


def mito_genes(record):
    genes = {}
    for f in record.features:
        product = f.qualifiers.get("product", [""])[0].strip().lower()
        if f.type == "CDS" and product in GENES:
            genes.setdefault(GENES[product], f.extract(record.seq))
    return genes


def rrna_gene(cell, marker):
    m = REGION.match(cell)
    if m:
        record = fetch(m["acc"])
        seq = record.seq[int(m["start"]) - 1:int(m["end"])]
        return seq.reverse_complement() if m["strand"] == "-" else seq
    record = fetch(cell)
    pattern = re.compile(RRNA[marker][1], re.I)
    hits = [f for f in record.features
            if f.type == "rRNA" and pattern.search(f.qualifiers.get("product", [""])[0])]
    return max(hits, key=len).extract(record.seq)   # longest feature if there are several


def write_fasta(path, entries):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        for taxon, seq in entries:
            f.write(f">{taxon}\n{str(seq).upper()}\n")


def main():
    with open(TABLE) as f:
        taxa = list(csv.DictReader(f, delimiter="\t"))

    mito = {gene: [] for gene in sorted(set(GENES.values()))}
    rdna = {marker: [] for marker in RRNA}
    for row in taxa:
        taxon = row["taxon"]
        genes = mito_genes(fetch(row["mito"]))
        for gene in mito:
            if gene in genes:
                mito[gene].append((taxon, genes[gene]))
            else:
                print(f"warning: {gene} missing for {taxon}")
        for marker, (column, _) in RRNA.items():
            rdna[marker].append((taxon, rrna_gene(row[column], marker)))

    for gene, entries in mito.items():
        write_fasta(OUT / "mito" / f"{gene}.fasta", entries)
    for marker, entries in rdna.items():
        write_fasta(OUT / f"{marker}.fasta", entries)
    print(f"{len(taxa)} taxa written to {OUT}/")


if __name__ == "__main__":
    main()
