#!/usr/bin/env python3
"""
Estimate how many genome positions (variant + invariant) are covered by calls in each
synthetic population, by sampling windows from the 1001 Genomes full-genome VCF
(all positions, with per-accession missing calls) through the public subset API:
  https://tools.1001genomes.org/api/v1/vcfsubset/strains/<ids>/regions/<Chr:a..b>/type/fullgenome/format/vcf

Systematic sample: windows of WIN bp every STEP bp along the 5 nuclear chromosomes (TAIR10),
with one random start offset (fixed seed).

Output (one row per sampled position):
  chrom pos ref alt kind n_<pop> x5  ac_<pop> x5  n_all het_all
    kind   : inv (ALT == '.'), snp (single-base biallelic), other (indel / multiallelic)
    n_<pop>: accessions of the population with a called genotype (each inbred accession = 1 haplotype)
    ac_<pop>: accessions carrying the ALT allele (only meaningful for kind == snp)
"""
import sys, os, gzip, random, subprocess, time, concurrent.futures as cf

WIN = 1000
NWIN = 600
SEED = 20261120
THREADS = 4
CHR = {"1": 30427671, "2": 19698289, "3": 23459830, "4": 18585056, "5": 26975502}
POPS = ["edge", "high_mutation_load", "high_polygenic_score", "low_mutation_load", "low_polygenic_score"]
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # the folder that contains scripts/
OUT = os.path.join(BASE, "data", "callable_sample")
# Optional arguments, for a spot check: output directory, and number of windows to fetch (the first N of the 600).
# Usage: python3 scripts/01_sample_callable_sites.py [output_dir] [n_windows]
if len(sys.argv) > 1: OUT = sys.argv[1]
ONLY = int(sys.argv[2]) if len(sys.argv) > 2 else None
os.makedirs(OUT, exist_ok=True)

pop_ids = {p: [l.strip() for l in open(f"{BASE}/data/pops/{p}.samples") if l.strip()] for p in POPS}
all_ids = [l.strip() for l in open(f"{BASE}/data/pops/all245.samples") if l.strip()]
ids_arg = ",".join(all_ids)

# systematic windows over the concatenated genome
G = sum(CHR.values())
step = G // NWIN
random.seed(SEED)
offset = random.randrange(step - WIN)
windows = []
cum = 0
bounds = []
for c, L in CHR.items():
    bounds.append((c, cum, cum + L)); cum += L
for i in range(NWIN):
    g = offset + i * step
    for c, a, b in bounds:
        if a <= g < b:
            s = g - a + 1
            e = min(s + WIN - 1, b - a)
            windows.append((c, s, e))
if ONLY: windows = windows[::max(1, len(windows) // ONLY)][:ONLY]   # spread over the genome
with open(f"{OUT}/windows.tsv", "w") as f:
    for w in windows: f.write("%s\t%d\t%d\n" % w)

def fetch(w):
    c, s, e = w
    out = f"{OUT}/win_{c}_{s}_{e}.tsv"
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return w, "cached"
    url = f"https://tools.1001genomes.org/api/v1/vcfsubset/strains/{ids_arg}/regions/Chr{c}:{s}..{e}/type/fullgenome/format/vcf"
    for attempt in range(4):
        r = subprocess.run(["curl", "-sS", "-m", "600", "-A", "curl", url], capture_output=True, text=True)
        txt = r.stdout
        if r.returncode == 0 and "#CHROM" in txt:
            break
        time.sleep(10 * (attempt + 1))
    else:
        return w, "FAILED"
    rows = []
    idx = None
    for line in txt.split("\n"):
        if not line or line.startswith("##"): continue
        f = line.split("\t")
        if line.startswith("#CHROM"):
            names = f[9:]
            col = {n: i for i, n in enumerate(names)}
            idx = {p: [col[a] for a in pop_ids[p] if a in col] for p in POPS}
            missing = [a for a in all_ids if a not in col]
            if missing: sys.stderr.write(f"missing samples in API output: {missing}\n")
            continue
        ref, alt = f[3], f[4]
        if alt == ".": kind = "inv"
        elif len(ref) == 1 and len(alt) == 1: kind = "snp"
        else: kind = "other"
        gts = [g.split(":", 1)[0] for g in f[9:]]
        called = [0 if g[0] == "." else 1 for g in gts]
        isalt = [1 if (g[0] != "." and g[0] != "0") else 0 for g in gts]
        het = sum(1 for g in gts if len(g) == 3 and g[0] != "." and g[0] != g[2])
        ns = [sum(called[i] for i in idx[p]) for p in POPS]
        acs = [sum(isalt[i] for i in idx[p]) for p in POPS]
        rows.append("\t".join([f[0], f[1], ref if len(ref) < 20 else "LONG", alt if len(alt) < 20 else "LONG", kind]
                              + [str(x) for x in ns] + [str(x) for x in acs] + [str(sum(called)), str(het)]))
    with open(out + ".tmp", "w") as fo:
        fo.write("\n".join(rows) + "\n")
    os.replace(out + ".tmp", out)
    return w, f"ok {len(rows)}"

t0 = time.time()
done = 0
with cf.ThreadPoolExecutor(THREADS) as ex:
    for w, status in ex.map(fetch, windows):
        done += 1
        if done % 20 == 0 or status == "FAILED":
            print(f"{done}/{len(windows)} {w} {status} elapsed {time.time()-t0:.0f}s", flush=True)
print("finished", time.time() - t0, flush=True)
