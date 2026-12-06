#!/usr/bin/env python
"""Power of the per-SNP geographic Hudson FST scan (MAF > 0.05) to detect differentiated SNPs (G3 review M7).

Single SNPs with known differentiation among the ten NAFO divisions are drawn into the empirical sample design:
the individuals of the scan (divisions_632.tsv with genotype data, 3N excluded), each keeping its own genotype
missingness (plink2 --missing over all chromosomes, as fst_sim_null_hudson_maf05.py), genotypes in Hardy-Weinberg
proportions within divisions. Per-SNP FST is computed exactly as hudson_maf05_agg.py (Bhatia et al. 2013 per pair,
pair informative with >= 40 genotyped individuals, >= 2 alleles per division and den > 0, ratio of averages over
>= 20 informative pairs), after the pooled MAF > 0.05 filter. Detection = FST above a threshold of the 100-shuffle
permutation null (results_np100/fst_perm_summary.json: q99.99, q99.999 and the null maximum). SNPs failing the
filters count as not detected.
Models of division allele frequencies around a mean frequency p:
 (1) island (Balding-Nichols): p_d ~ Beta(p(1-F)/F, (1-p)(1-F)/F), F the expected FST among divisions
 (2) latitudinal cline: p_d = p + dp (lat_d - mean lat) / (lat range), dp the south-north frequency difference
 (3) one division diverged: p_d = p except one division at p + dp (3K, largest sample, and 4S, smallest)
Usage: fst_power_sim.py OUT_DIR [N_REP]
"""
import sys, os, glob, json, itertools
import numpy as np, pandas as pd

OUT = sys.argv[1]; NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
os.makedirs(OUT, exist_ok=True)
HERE = os.path.dirname(os.path.abspath(__file__))
FD = "/sietch_colab/data_share/illex/popgen_data/analysis/steps/17_ensemble_scan/fst_maf05"
META = "/sietch_colab/data_share/illex/popgen_data/seq_data/baker_2025/docs/Squid_Meta_Sept2024_Simple.txt"
TH = json.load(open(f"{FD}/results_np100/fst_perm_summary.json"))["thresholds"]
TKEYS = ["q99.99", "q99.999", "null_max"]

div = {}
for ln in open(f"{HERE}/../config/divisions_632.tsv"):
    if ln.startswith("#"): continue
    iid, pop = ln.split()[:2]; div[iid] = pop
miss, obs = {}, {}
for f in glob.glob(f"{FD}/perchrom/miss_*.smiss"):
    for ln in open(f):
        if ln.startswith("#"): continue
        x = ln.split(); miss[x[0]] = miss.get(x[0], 0) + int(x[1]); obs[x[0]] = obs.get(x[0], 0) + int(x[2])
IIDS = [i for i in div if i in obs]
DIVS = sorted(set(div[i] for i in IIDS)); assert len(DIVS) == 10
LAB = np.array([DIVS.index(div[i]) for i in IIDS]); FMISS = np.array([miss[i] / obs[i] for i in IIDS])
m = pd.read_csv(META, sep="\t"); lat = m.groupby("Zone").Lat.mean()
LAT = np.array([lat[d[1:]] for d in DIVS]); LATS = (LAT - LAT.mean()) / (LAT.max() - LAT.min())
PAIRS = list(itertools.combinations(range(10), 2))
rng = np.random.default_rng(20261206)
print(f"{len(IIDS)} individuals, sizes {dict(zip(DIVS, np.bincount(LAB).tolist()))}, mean missing {FMISS.mean():.3f}")
print("division latitudes", dict(zip(DIVS, LAT.round(2).tolist())))


def hudson(A, O):
    """A, O: (R, 10) alt and allele counts -> per-SNP FST (NaN if < 20 informative pairs)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        P = np.where(O > 0, A / O, np.nan)
        ns = np.zeros(len(A)); ds = np.zeros(len(A)); k = np.zeros(len(A), int)
        for i, j in PAIRS:
            p1, p2, n1, n2 = P[:, i], P[:, j], O[:, i], O[:, j]
            num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
            den = p1 * (1 - p2) + p2 * (1 - p1)
            ok = (n1 / 2 + n2 / 2 >= 40) & (n1 >= 2) & (n2 >= 2) & np.isfinite(num) & (den > 0)
            ns += np.where(ok, num, 0); ds += np.where(ok, den, 0); k += ok
        return np.where(k >= 20, ns / ds, np.nan)


def pop_fst(pd_):
    """Hudson FST of the division frequencies themselves (no sampling), ratio of averages over the 45 pairs."""
    n = sum((pd_[:, i] - pd_[:, j]) ** 2 for i, j in PAIRS)
    d = sum(pd_[:, i] * (1 - pd_[:, j]) + pd_[:, j] * (1 - pd_[:, i]) for i, j in PAIRS)
    return n / d


def sample(pdiv):
    """pdiv: (R, 10) division frequencies -> per-SNP sample FST after the MAF filter."""
    R = len(pdiv); pi = pdiv[:, LAB]
    g = rng.binomial(2, pi); called = rng.random(pi.shape) >= FMISS
    A = np.zeros((R, 10)); O = np.zeros((R, 10))
    for d in range(10):
        s = LAB == d
        A[:, d] = (g[:, s] * called[:, s]).sum(1); O[:, d] = 2 * called[:, s].sum(1)
    q = A.sum(1) / O.sum(1); maf = np.minimum(q, 1 - q)
    f = hudson(A, O); f[maf <= 0.05] = np.nan
    return f


def summarise(f, pdiv):
    r = {"pop_fst_mean": float(np.nanmean(pop_fst(pdiv))), "sample_fst_median": float(np.nanmedian(f)),
         "pass_filters": float(np.isfinite(f).mean())}
    for t in TKEYS: r[f"power_{t}"] = float((np.nan_to_num(f, nan=-1) > TH[t]).mean())
    return r


res = {"n_individuals": len(IIDS), "n_rep": NREP, "thresholds": {t: TH[t] for t in TKEYS},
       "division_lat": dict(zip(DIVS, LAT.round(3).tolist())), "island": [], "cline": [], "one_division": []}
for p in (0.1, 0.3, 0.5):
    for F in (0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3):
        a, b = p * (1 - F) / F, (1 - p) * (1 - F) / F
        pdiv = rng.beta(a, b, (NREP, 10))
        res["island"].append({"p": p, "F": F, **summarise(sample(pdiv), pdiv)})
    for dp in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6):
        pdiv = np.clip(p + dp * LATS, 0.001, 0.999)[None, :].repeat(NREP, 0)
        res["cline"].append({"p": p, "dp": dp, **summarise(sample(pdiv), pdiv)})
    for dname in ("D3K", "D4S"):
        for dp in (0.05, 0.1, 0.15, 0.2, 0.3, 0.4):
            pd0 = np.full(10, p); pd0[DIVS.index(dname)] = min(p + dp, 0.999)
            pdiv = pd0[None, :].repeat(NREP, 0)
            res["one_division"].append({"p": p, "division": dname, "dp": dp, **summarise(sample(pdiv), pdiv)})
    print(f"p={p} done", flush=True)
json.dump(res, open(f"{OUT}/fst_power.json", "w"), indent=1)
for k in ("island", "cline", "one_division"):
    pd.DataFrame(res[k]).to_csv(f"{OUT}/fst_power_{k}.tsv", sep="\t", index=False, float_format="%.4g")
    print(pd.DataFrame(res[k]).to_string(index=False, float_format=lambda x: f"{x:.3g}"))
