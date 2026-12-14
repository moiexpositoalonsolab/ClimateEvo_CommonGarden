#!/usr/bin/env python3
"""
Combine vcftools output (per-site pi, allele counts, Fst logs) with the sampled count of
covered genome positions to get, per synthetic population:
  segregating sites S, pi per SNP, pi per bp, Watterson's theta per bp, and pairwise Fst.

Covered positions: from scripts/01_sample_callable_sites.py (windows of the 1001 Genomes
full-genome VCF). A position counts as covered for a population when at least MINFRAC of
its accessions have a call. The same rule is applied to the SNPs in the numerator.
Positions that are indels or multi-allelic in the 1001 Genomes panel are left out of the
denominator, because the SNP VCF (1001gbi) only holds biallelic SNPs.

Each inbred accession is one haplotype: n = accessions called (vcftools N_CHR / 2).
vcftools --site-pi uses n = 2 x accessions; both versions are reported.
"""
import os, glob, re, subprocess, sys
import numpy as np, pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # the folder that contains scripts/
os.chdir(BASE)
G = 119146348  # TAIR10 nuclear genome, Chr1-5
POPS = ["edge", "high_mutation_load", "high_polygenic_score", "low_mutation_load", "low_polygenic_score"]
NACC = {p: sum(1 for l in open(f"data/pops/{p}.samples") if l.strip()) for p in POPS}
THR = {"n>=2": None, ">=50%": 0.5, ">=80%": 0.8}
MAIN = ">=50%"

def min_n(p, key):
    return 2 if THR[key] is None else max(2, int(np.ceil(THR[key] * NACC[p])))

# ---------- sampled windows: covered positions ----------
cols = ["chrom", "pos", "ref", "alt", "kind"] + [f"n_{p}" for p in POPS] + [f"ac_{p}" for p in POPS] + ["n_all", "het_all"]
wins = []
for f in sorted(glob.glob("data/callable_sample/win_*.tsv")):
    d = pd.read_csv(f, sep="\t", header=None, names=cols, dtype={"chrom": str, "ref": str, "alt": str, "kind": str})
    d["win"] = os.path.basename(f)
    wins.append(d)
S = pd.concat(wins, ignore_index=True)
nwin = S["win"].nunique()
winlen = S.groupby("win").size()
print(f"sampled windows: {nwin}, positions: {len(S)}, fraction of genome: {len(S)/G:.4%}")
print("position kinds:", S["kind"].value_counts().to_dict(), "| het calls:", int(S["het_all"].sum()))

cov = {}  # (pop, thr) -> (fraction, se, L, L_se)
for p in POPS:
    for key in THR:
        ok = (S[f"n_{p}"] >= min_n(p, key)) & (S["kind"] != "other")
        per_win = ok.groupby(S["win"]).sum() / winlen
        frac = ok.sum() / len(S)
        se = per_win.std(ddof=1) / np.sqrt(nwin)
        cov[(p, key)] = (frac, se, frac * G, se * G)
# mean number of pairwise comparisons per position (for the comparison-weighted estimate)
comps = {}
for p in POPS:
    n = S[f"n_{p}"].where(S["kind"] != "other", 0).astype(float)
    c = n * (n - 1) / 2
    per_win = c.groupby(S["win"]).sum() / winlen
    comps[p] = (c.sum() / len(S), per_win.std(ddof=1) / np.sqrt(nwin))

# ---------- vcftools per-site output ----------
def a_n(n):
    # harmonic number a_n = sum_{i=1}^{n-1} 1/i, vectorised lookup
    H = np.concatenate([[0.0, 0.0], np.cumsum(1.0 / np.arange(1, 400))])
    return H[n]

rows, sens = [], []
cnt = {}
for p in POPS:
    cf = f"results/vcftools/{p}.frq.count"
    tsv = cf + ".tsv"
    if not os.path.exists(tsv):
        subprocess.run(f"""awk 'NR>1{{split($5,a,":");split($6,b,":");print $1"\\t"$2"\\t"$4"\\t"a[2]"\\t"b[2]}}' {cf} > {tsv}""", shell=True, check=True)
    c = pd.read_csv(tsv, sep="\t", header=None, names=["chrom", "pos", "nchr", "c1", "c2"], dtype={"chrom": str})
    pi = pd.read_csv(f"results/vcftools/{p}.sites.pi", sep="\t", dtype={"CHROM": str})
    assert len(c) == len(pi) and (c["pos"].values == pi["POS"].values).all(), "site order differs"
    n = (c["nchr"].values // 2).astype(int)           # accessions called
    x1 = c["c1"].values / 2.0; x2 = c["c2"].values / 2.0   # haplotype counts (homozygous inbred lines)
    odd = int(((c["c1"].values % 2) != 0).sum())
    piv = pi["PI"].values.astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        pih = np.where(n >= 2, 2 * x1 * x2 / (n * (n - 1.0)), np.nan)
    seg = (c["c1"].values > 0) & (c["c2"].values > 0)
    cnt[p] = (c["chrom"].values, c["pos"].values, n, x1, x2)
    print(f"{p}: VCF sites {len(c):,}; sites with odd allele counts (heterozygous calls): {odd:,}")
    for key in THR:
        m = n >= min_n(p, key)
        Sseg = int((seg & m).sum())
        sum_pi_v = np.nansum(piv[m]); sum_pi_h = np.nansum(pih[m])
        sum_inv_a = (1.0 / a_n(n[seg & m])).sum()
        frac, se, L, Lse = cov[(p, key)]
        r = dict(population=p, n_accessions=NACC[p], site_filter=key, min_accessions_called=min_n(p, key),
                 snp_sites_in_vcf_passing=int(m.sum()), segregating_sites=Sseg,
                 covered_fraction=frac, covered_fraction_se=se, covered_bp=L, covered_bp_se=Lse,
                 pi_per_snp_vcftools=sum_pi_v / m.sum(), pi_per_segregating_site_vcftools=sum_pi_v / Sseg,
                 sum_pi_vcftools=sum_pi_v, sum_pi_haploid=sum_pi_h,
                 pi_per_bp_vcftools=sum_pi_v / L, pi_per_bp_haploid=sum_pi_h / L,
                 pi_per_bp_rel_se=se / frac,
                 thetaW_per_bp=sum_inv_a / L, thetaW_total=sum_inv_a,
                 S_per_bp=Sseg / L, mean_n_called_at_seg_sites=float(n[seg & m].mean()))
        if key == "n>=2":
            # comparison-weighted (pixy-style): sum of differences / sum of comparisons over all covered positions
            diffs = np.nansum((x1 * x2)[n >= 2])
            r["pi_per_bp_comparison_weighted"] = diffs / (comps[p][0] * G)
        rows.append(r)
    # in-window direct estimate (uses only the sampled windows, invariant sites counted directly)
    w = S[S["kind"] != "other"]
    nn = w[f"n_{p}"].values.astype(float); ac = w[f"ac_{p}"].values.astype(float)
    mm = nn >= min_n(p, MAIN)
    isnp = (w["kind"].values == "snp") & mm
    pih_w = 2 * ac[isnp] * (nn[isnp] - ac[isnp]) / (nn[isnp] * (nn[isnp] - 1))
    sens.append(dict(population=p, positions_in_windows=int(mm.sum()), pi_per_bp_direct_in_windows=pih_w.sum() / mm.sum(),
                     S_in_windows=int(((ac[isnp] > 0) & (ac[isnp] < nn[isnp])).sum())))

R = pd.DataFrame(rows)
R.to_csv("results/diversity_per_population_all_filters.csv", index=False)
main = R[R.site_filter == MAIN].copy()
main = main.merge(pd.DataFrame(sens), on="population")
main.to_csv("results/diversity_per_population.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print("\n== main filter", MAIN, "==")
print(main[["population", "n_accessions", "segregating_sites", "covered_bp", "covered_bp_se", "pi_per_snp_vcftools",
            "pi_per_bp_vcftools", "pi_per_bp_haploid", "pi_per_bp_rel_se", "thetaW_per_bp", "pi_per_bp_direct_in_windows"]].to_string(index=False))
print("\n== sensitivity to site filter ==")
print(R[["population", "site_filter", "segregating_sites", "covered_bp", "pi_per_bp_vcftools", "thetaW_per_bp", "pi_per_bp_comparison_weighted"]].to_string(index=False))

# ---------- Fst ----------
fst = []
for kind in ["all", "noshared"]:
    for lg in sorted(glob.glob(f"results/vcftools/fst_{kind}__*.stdout")):   # vcftools log text (stderr) was redirected here
        a, b = os.path.basename(lg)[:-len(".stdout")].split("__")[1:3]
        t = open(lg).read()
        mean = re.search(r"mean Fst estimate: (\S+)", t); wt = re.search(r"weighted Fst estimate: (\S+)", t)
        kept = re.search(r"After filtering, kept (\d+) out of", t)
        fst.append(dict(pop1=a, pop2=b, accessions=kind, n_individuals_used=int(kept.group(1)) if kept else None,
                        wc_fst_mean=float(mean.group(1)) if mean else np.nan, wc_fst_weighted=float(wt.group(1)) if wt else np.nan))
F = pd.DataFrame(fst)
# Hudson Fst (ratio of averages, Bhatia et al. 2013) from the haplotype counts, all accessions
hud = []
for i, a in enumerate(POPS):
    for b in POPS[i + 1:]:
        _, _, n1, x1, _ = cnt[a]; _, _, n2, x2, _ = cnt[b]
        m = (n1 >= min_n(a, MAIN)) & (n2 >= min_n(b, MAIN))
        p1 = x1[m] / n1[m]; p2 = x2[m] / n2[m]; q1 = n1[m]; q2 = n2[m]
        # x1 is the count of the first (REF) allele in both populations
        num = (p1 - p2) ** 2 - p1 * (1 - p1) / (q1 - 1) - p2 * (1 - p2) / (q2 - 1)
        den = p1 * (1 - p2) + p2 * (1 - p1)
        hud.append(dict(pop1=a, pop2=b, hudson_fst_all=num.sum() / den.sum(), dxy_per_bp=den.sum() / min(cov[(a, MAIN)][2], cov[(b, MAIN)][2])))
H = pd.DataFrame(hud)
W = F.pivot_table(index=["pop1", "pop2"], columns="accessions", values=["wc_fst_weighted", "wc_fst_mean", "n_individuals_used"]).reset_index()
W.columns = ["_".join([x for x in c if x]) for c in W.columns]
W = W.merge(H, on=["pop1", "pop2"])
shared = {}
for i, a in enumerate(POPS):
    for b in POPS[i + 1:]:
        sa = set(open(f"data/pops/{a}.samples").read().split()); sb = set(open(f"data/pops/{b}.samples").read().split())
        shared[(a, b)] = len(sa & sb)
W["shared_accessions"] = [shared[(a, b)] for a, b in zip(W.pop1, W.pop2)]
W.to_csv("results/fst_pairwise.csv", index=False)
print("\n== pairwise Fst ==")
print(W.to_string(index=False))
