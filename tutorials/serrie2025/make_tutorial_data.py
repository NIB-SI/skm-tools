"""Make the trimmed input files of tutorial-gwas.ipynb from the full downloads (run once, by hand).

    python make_tutorial_data.py <Prunus_armeniaca_Marouch_n14.gff3.gz> <parm_Mercator4v7_results.txt>

The GFF3 is from the Genome Database for Rosaceae, the Mercator4 result from GoMapMan2.

- Prunus_armeniaca_Marouch_n14_near-gwas.gff3.gz: every gene (with its transcripts, exons, CDS, UTRs)
  that starts or ends within WINDOW bp of an apricot GWAS hit of Table_QTLs_per_trait_per_model.csv.
  The nearest gene of every hit is far closer than WINDOW, so the SNP-gene links are the same as
  with the full annotation.
- parm_Mercator4v7_bins.tsv.gz: the bin codes, names and identifiers of the Mercator4 result of
  GoMapMan2 (https://gomapman2.nib.si) (all genes; descriptions dropped).
"""
import gzip
import re
import sys
from pathlib import Path

import pandas as pd

WINDOW = 20_000
HERE = Path(__file__).parent
gff_in, mercator_in = sys.argv[1:3]

hits = pd.read_csv(HERE / "Table_QTLs_per_trait_per_model.csv", sep=";")
hits = hits[hits["Specie"] == "apricot"]
pos = {c: sorted(p) for c, p in hits.groupby(hits["Chromosome"].astype(str))["Position"]}


def near(chrom, start, end):
    return any(start - WINDOW <= p <= end + WINDOW for p in pos.get(chrom.removeprefix("chr"), []))


keep_ids, lines = set(), []
with gzip.open(gff_in, "rt") as fh:
    rows = [line for line in fh if not line.startswith("#") and line.count("\t") >= 8]
for line in rows:                       # genes near a hit
    f = line.split("\t")
    if f[2] == "gene" and near(f[0], int(f[3]), int(f[4])):
        keep_ids.add(re.search(r"ID=([^;\n]+)", f[8]).group(1))
for _ in range(3):                      # their transcripts, then the transcripts' parts
    for line in rows:
        f = line.split("\t")
        m, p = re.search(r"ID=([^;\n]+)", f[8]), re.search(r"Parent=([^;\n]+)", f[8])
        if p and set(p.group(1).split(",")) & keep_ids and m:
            keep_ids.add(m.group(1))
with gzip.open(HERE / "Prunus_armeniaca_Marouch_n14_near-gwas.gff3.gz", "wt") as out:
    out.write("##gff-version 3\n")
    for line in rows:
        f = line.split("\t")
        m, p = re.search(r"ID=([^;\n]+)", f[8]), re.search(r"Parent=([^;\n]+)", f[8])
        if (m and m.group(1) in keep_ids) or (p and set(p.group(1).split(",")) & keep_ids):
            out.write(line)

merc = pd.read_csv(mercator_in, sep="\t", dtype=str, quoting=3)
merc[["BINCODE", "NAME", "IDENTIFIER"]].to_csv(HERE / "parm_Mercator4v7_bins.tsv.gz", sep="\t", index=False,
                                                 quoting=3)
