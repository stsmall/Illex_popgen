#!/usr/bin/env python
"""Permutation spread of upper-tail counts for the per-SNP geographic Hudson FST null (MAF > 0.05).

For the autosomes outside the chr2 inversion (60.54-79.50 Mb), counts the SNPs above each pooled
null threshold (fst_perm_summary.json, from perm_outlier_test.py) in the real labels (perm/00) and
in every shuffled permutation (perm/01..NN). Reports the permutation mean, SD, min and max, and
p_perm = (1 + #permutations with count >= observed) / (1 + NN).
Usage: perm_tail_counts.py PERM_DIR RESULTS_DIR   (writes RESULTS_DIR/fst_tail_count_by_perm.json)
"""
import sys, os, json, numpy as np
P, R = sys.argv[1:3]
S = json.load(open(f"{R}/fst_perm_summary.json")); T = S["thresholds"]
chroms = [str(c) for c in range(1, 46)]
pos = np.concatenate([np.load(f"{P}/{c}.pos.npy") for c in chroms])
chrom = np.concatenate([np.full(len(np.load(f"{P}/{c}.pos.npy")), c, dtype=object) for c in chroms])
keep = ~((chrom == "2") & (pos >= 60_540_000) & (pos <= 79_500_000))
perms = sorted(d for d in os.listdir(P) if d.isdigit())
ks = ["q99.9", "q99.99", "q99.999"]
counts = {}
for k in perms:
    x = np.concatenate([np.load(f"{P}/{k}/{c}.fst.npy") for c in chroms])[keep]
    counts[k] = [int(np.sum(x > T[q])) for q in ks]  # NaN compares False
obs = counts["00"]; null = np.array([counts[k] for k in perms if k != "00"])
res = {}
for i, q in enumerate(ks):
    v = null[:, i]
    res[q] = {"observed": obs[i], "perm_mean": float(v.mean()), "perm_sd": float(v.std(ddof=1)),
              "perm_min": int(v.min()), "perm_max": int(v.max()), "z": float((obs[i] - v.mean()) / v.std(ddof=1)),
              "p_perm": float((1 + np.sum(v >= obs[i])) / (1 + len(v))), "n_permutations": int(len(v))}
json.dump(res, open(f"{R}/fst_tail_count_by_perm.json", "w"), indent=1)
print(json.dumps(res, indent=1))
