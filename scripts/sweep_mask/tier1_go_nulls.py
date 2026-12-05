"""Nulls for the Tier-1 gene-ontology enrichment (G3 review M8).

Same gene sets, background and test as tier1_go.py (genes with EnTAP GO terms in the annotation GFF, chrZ excluded,
one-sided Fisher = hypergeometric upper tail per term with >=1 Tier-1 gene and >=3 background genes, BH FDR). The
calls are the 623 rows of hmm_decode_masked/tier1_markov_calls.tsv, the input of the published
hmm_decode_masked/tier1_GO_enrichment.tsv, with background genes inside multicopy_block_mask.bed removed. This
reproduces the published run (N_tier1 = 475, 124 terms at FDR < 0.05). Shifted calls that land in the mask gain no genes.

(1) Circular shift: every call on a chromosome is moved by one random offset (modulo chromosome length), keeping
    call number, width and spacing. Genes overlapping the shifted calls form the null set, so gene length and
    window overlap are kept. Per shift: number of terms at FDR < 0.05 and fold of the leading terms.
(2) BGS-robust set against size-matched subsets: random subsets of the 623 calls of the size of the
    background-selection-robust set (tier1_BGS_robust_calls.tsv), drawn within deciles of flanking coding density
    (flank_cds in tier1_BGS_test.tsv) in the proportions of the BGS-robust set, and also unmatched.
Usage: tier1_go_nulls.py OUT_DIR [N_REP]
"""
import sys, os, json, numpy as np, pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

OUT = sys.argv[1]; NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
os.makedirs(OUT, exist_ok=True)
R = "/sietch_colab/data_share/illex/popgen_data/analysis/steps/14_sweep_seqmodel/results/empirical_scan_fullsfs/hmm_decode_masked"
MASK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "multicopy_block_mask.bed")
E = "/sietch_colab/data_share/illex/annotations/gene_annotation_dir/project/functional_entap/entap_outfiles/final_results/annotated_gene_ontology_terms.tsv"
GFF = "/sietch_colab/data_share/illex/andy_links/Illex_F24.gene_lnc_pseudo.func.fix.sq3.FINAL.v2.gff3"
FAI = "/sietch_colab/data_share/illex/assembly/current_assembly_version/Illex_F24.primary.clean.fa.fai"
KEY = {"GO:0009416": "response to light stimulus", "GO:0009314": "response to radiation",
       "GO:0048812": "neuron projection morphogenesis", "GO:0000902": "cell morphogenesis",
       "GO:0048699": "generation of neurons", "GO:0048666": "neuron development",
       "GO:0006366": "transcription by RNA polymerase II", "GO:0009583": "detection of light stimulus",
       "GO:0007602": "phototransduction"}

# ---- genes, background, GO incidence (as tier1_go.py) ----
e = pd.read_csv(E, sep="\t"); e["gene"] = e.query_sequence.str.replace(r"-mRNA-\d+$", "", regex=True)
e = e.drop_duplicates(["gene", "go_id"])
g = []
for ln in open(GFF):
    if ln[0] == "#": continue
    f = ln.split("\t")
    if len(f) > 8 and f[2] == "gene":
        gid = [kv.split("=", 1)[1] for kv in f[8].split(";") if kv.startswith("ID=")]
        if gid: g.append((f[0], int(f[3]), int(f[4]), gid[0].replace("gene-", "")))
G = pd.DataFrame(g, columns=["chrom", "s", "e", "gene"]); G["chrom"] = G.chrom.astype(str); G = G[G.chrom != "Z"]
mk = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"]); mk["c"] = mk.c.astype(str)
inm = np.zeros(len(G), bool)
for r in mk.itertuples(): inm |= (G.chrom.values == r.c) & (G.s.values < r.e) & (G.e.values > r.s)
G = G[~inm]  # background genes inside the multicopy-block mask removed, as tier1_go.py with MASK
bg = sorted(set(G.gene) & set(e.gene)); gidx = {x: i for i, x in enumerate(bg)}
Gb = G[G.gene.isin(gidx)].copy(); Gb["i"] = Gb.gene.map(gidx)
e = e[e.gene.isin(gidx)]
terms = sorted(e.go_id.unique()); tidx = {t: j for j, t in enumerate(terms)}
M = np.zeros((len(bg), len(terms)), np.uint8)
M[e.gene.map(gidx).to_numpy(), e.go_id.map(tidx).to_numpy()] = 1
b = M.sum(0).astype(int); NB = len(bg); okb = b >= 3
bychr = {c: (d.s.to_numpy(), d.e.to_numpy(), d.i.to_numpy()) for c, d in Gb.groupby("chrom")}


def genes_of(chrom, start, end):
    """Background-gene indices overlapping any call [start, end] (1-based inclusive, as GFF)."""
    hit = set()
    for c, s0, e0 in zip(chrom, start, end):
        if c not in bychr: continue
        s, en, ix = bychr[c]
        hit.update(ix[(s <= e0) & (en >= s0)].tolist())
    return np.fromiter(hit, int)


def enrich(ix):
    NT = len(ix); a = M[ix].sum(0).astype(int)
    keep = okb & (a >= 1)
    p = np.ones(len(terms)); p[keep] = hypergeom.sf(a[keep] - 1, NB, b[keep], NT)
    fdr = np.ones(len(terms)); fdr[keep] = multipletests(p[keep], method="fdr_bh")[1]
    fold = np.where(b > 0, (a / max(NT, 1)) / (b / NB), np.nan)
    return NT, int((fdr < 0.05).sum()), fold, fdr


calls = pd.read_csv(f"{R}/tier1_markov_calls.tsv", sep="\t"); calls["chrom"] = calls.chrom.astype(str)
# observed (check against the published run through the overlap list in tier1_genes.tsv)
obs_ix = genes_of(calls.chrom, calls.start, calls.end)
t = pd.read_csv(f"{R}/tier1_genes.tsv", sep="\t"); t["chrom"] = t.chrom.astype(str)
pub = set(t[t.overlap == "overlap"].gene) & set(gidx)
assert set(np.array(bg)[obs_ix]) == pub, (len(obs_ix), len(pub))
NT0, n0, fold0, fdr0 = enrich(obs_ix)
print(f"observed N_tier1={NT0} terms FDR<0.05={n0}")
res = {"observed": {"N_tier1": NT0, "n_FDR05": n0, "terms": {KEY[k]: {"fold": float(fold0[tidx[k]]), "FDR": float(fdr0[tidx[k]])}
                                                         for k in KEY if k in tidx}}}

# ---- (1) circular shift ----
L = {l.split()[0]: int(l.split()[1]) for l in open(FAI)}
rng = np.random.default_rng(20261205)
sh_n, sh_fold, sh_NT = [], [], []
for r in range(NREP):
    st, en = calls.start.to_numpy().copy(), calls.end.to_numpy().copy()
    for c in calls.chrom.unique():
        m = (calls.chrom == c).to_numpy(); Lc = L[c]; off = rng.integers(0, Lc)
        st[m] = (st[m] - 1 + off) % Lc + 1; en[m] = st[m] + (calls.end.to_numpy()[m] - calls.start.to_numpy()[m])
    NT, n, fold, _ = enrich(genes_of(calls.chrom, st, en))
    sh_n.append(n); sh_NT.append(NT); sh_fold.append([fold[tidx[k]] if k in tidx else np.nan for k in KEY])
sh_n = np.array(sh_n); sh_fold = np.array(sh_fold)
res["circular_shift"] = {"n_rep": NREP, "N_tier1_mean": float(np.mean(sh_NT)),
    "n_FDR05": {"mean": float(sh_n.mean()), "q95": float(np.quantile(sh_n, .95)), "max": int(sh_n.max()),
                "p": float((1 + (sh_n >= n0).sum()) / (1 + NREP))},
    "terms": {}}
for j, k in enumerate(KEY):
    if k not in tidx: continue
    v = sh_fold[:, j]; v = v[np.isfinite(v)]; o = fold0[tidx[k]]
    res["circular_shift"]["terms"][KEY[k]] = {"obs_fold": float(o), "null_mean": float(v.mean()), "null_q95": float(np.quantile(v, .95)),
                                              "p": float((1 + (v >= o).sum()) / (1 + len(v)))}

# ---- (2) BGS-robust against size-matched subsets ----
bt = pd.read_csv(f"{R}/tier1_BGS_test.tsv", sep="\t"); bt["chrom"] = bt.chrom.astype(str)
br = pd.read_csv(f"{R}/tier1_BGS_robust_calls.tsv", sep="\t"); br["chrom"] = br.chrom.astype(str)
bt["dec"] = pd.qcut(bt.flank_cds.rank(method="first"), 10, labels=False)
key = lambda d: list(zip(d.chrom, d.start))
bt["robust"] = pd.Series(key(bt)).isin(set(key(br))).to_numpy()
assert bt.robust.sum() == len(br)
NTb, nb_, foldb, fdrb = enrich(genes_of(br.chrom, br.start, br.end))
need = bt[bt.robust].groupby("dec").size()
out2 = {"n_calls": int(len(br)), "N_tier1": NTb, "n_FDR05": nb_, "per_decile_needed": need.to_dict(),
        "per_decile_available": bt.groupby("dec").size().to_dict()}
for mode in ("cds_matched", "unmatched"):
    ns, fs = [], []
    for r in range(NREP):
        if mode == "cds_matched":
            pick = np.concatenate([rng.choice(bt.index[bt.dec == d], size=k, replace=False) for d, k in need.items()])
        else:
            pick = rng.choice(bt.index, size=len(br), replace=False)
        s = bt.loc[pick]
        _, n, fold, _ = enrich(genes_of(s.chrom, s.start, s.end))
        ns.append(n); fs.append([fold[tidx[k]] if k in tidx else np.nan for k in KEY])
    ns = np.array(ns); fs = np.array(fs)
    o = {"n_FDR05": {"mean": float(ns.mean()), "q95": float(np.quantile(ns, .95)), "p": float((1 + (ns >= nb_).sum()) / (1 + NREP))}, "terms": {}}
    for j, k in enumerate(KEY):
        if k not in tidx: continue
        v = fs[:, j]; v = v[np.isfinite(v)]; ob = foldb[tidx[k]]
        o["terms"][KEY[k]] = {"obs_fold": float(ob), "obs_FDR": float(fdrb[tidx[k]]), "null_mean": float(v.mean()),
                              "null_q95": float(np.quantile(v, .95)), "p": float((1 + (v >= ob).sum()) / (1 + len(v)))}
    out2[mode] = o
res["bgs_vs_subsets"] = out2
json.dump(res, open(f"{OUT}/tier1_go_nulls.json", "w"), indent=1)
print(json.dumps(res, indent=1))
