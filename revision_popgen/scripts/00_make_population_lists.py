#!/usr/bin/env python3
"""
Accession lists of the five synthetic populations, from the `hyp` column of
data-external/Dataset_2_experimental_and_fitness_information.csv
(= ClimateEvo_CommonGarden/data/Dataset_2_experimental_and_fitness_information.csv; one row per plant).
Writes data/pops/<population>.samples (one 1001 Genomes ecotype id per line, sorted as integers)
and data/pops/all245.samples (the union).
Usage: python3 scripts/00_make_population_lists.py [output_dir]
"""
import os, sys, csv
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(BASE, "data", "pops")
os.makedirs(out, exist_ok=True)
pops = {}
with open(os.path.join(BASE, "data-external", "Dataset_2_experimental_and_fitness_information.csv")) as f:
    for r in csv.DictReader(f):
        pops.setdefault(r["hyp"].strip().replace(" ", "_"), set()).add(int(r["id"]))
allids = set()
for p, ids in sorted(pops.items()):
    allids |= ids
    with open(os.path.join(out, p + ".samples"), "w") as f:
        f.write("".join(f"{i}\n" for i in sorted(ids)))
    print(f"{p}: {len(ids)} accessions")
with open(os.path.join(out, "all245.samples"), "w") as f:
    f.write("".join(f"{i}\n" for i in sorted(allids)))
print(f"all: {len(allids)} accessions")
