"""Find species that have a mitogenome, an 18S and a 28S record in GenBank.

For each family (Lampyridae as ingroup, Elateridae and Cantharidae as outgroups)
NCBI nuccore is searched once per marker, and the species found for all three
markers are listed with their accessions. The list was then checked by hand;
the chosen records are in data/taxa.tsv.

Usage:
    export NCBI_EMAIL=you@example.org
    python scripts/01_find_candidates.py > candidates.tsv
"""
import json
import os
import re
import time
from collections import defaultdict

from Bio import Entrez

Entrez.email = os.environ.get("NCBI_EMAIL", "")

FAMILIES = ["Lampyridae", "Elateridae", "Cantharidae"]

MARKERS = {
    # the length window keeps complete and near-complete mitogenomes, not single COI records
    "mito": "mitochondrion[Filter] AND 10000:25000[SLEN]",
    # the length cap drops genome scaffolds but keeps whole rDNA operons (up to ~20 kb)
    "18S": '(18S[Title] OR "small subunit ribosomal RNA"[Title]) AND 300:25000[SLEN]',
    "28S": '(28S[Title] OR "large subunit ribosomal RNA"[Title]) AND 300:25000[SLEN]',
}


def search(query):
    """Return {organism: [accession (length), ...]} for one nuccore query."""
    ids = Entrez.read(Entrez.esearch(db="nuccore", term=query, retmax=3000))["IdList"]
    found = defaultdict(list)
    for i in range(0, len(ids), 200):
        handle = Entrez.esummary(db="nuccore", id=",".join(ids[i:i + 200]), retmode="json")
        result = json.load(handle)["result"]
        for uid in result["uids"]:
            doc = result[uid]
            # keep the full organism name: cutting it to two words would merge
            # different specimens such as 'Luciola sp. FM20' and 'Luciola sp. 6'
            organism = re.sub(r"\s+", " ", doc["organism"].strip())
            found[organism].append(f"{doc['accessionversion']} ({doc['slen']} bp)")
        time.sleep(0.4)
    return found


def main():
    if not Entrez.email:
        raise SystemExit("Set NCBI_EMAIL first.")
    print("family\tspecies\t" + "\t".join(MARKERS))
    for family in FAMILIES:
        hits = {m: search(f"{family}[Organism] AND ({q})") for m, q in MARKERS.items()}
        complete = set.intersection(*(set(h) for h in hits.values()))
        for species in sorted(complete):
            cells = [", ".join(hits[m][species]) for m in MARKERS]
            print(family, species, *cells, sep="\t")


if __name__ == "__main__":
    main()
