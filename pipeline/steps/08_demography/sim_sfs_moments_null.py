#!/usr/bin/env python
"""Folded genome-wide SFS simulated under the fitted moments 2-epoch growth model, as input to Stairway Plot 2
(test of the 1,200-3,000-generation dip, G3 review minor 20). msprime: N_ANC=547,928 constant before T=769,519
generations, exponential growth to N0=6,808,096 at present; 1,266 haploid samples (633 diploids), mu=3e-9,
r=5.51e-10 per bp (the effective rate fitted to the collinear chr2 baseline, the lowest estimate, which gives the
noisiest SFS). The genome is L=1,340,915,910 bp (the blueprint L) simulated as independent 100-kb chunks.
Usage: sim_sfs_moments_null.py REP OUT.txt [NPROC]   (one replicate; seeds from REP)"""
import sys, numpy as np, msprime
from multiprocessing import Pool
REP, OUT = int(sys.argv[1]), sys.argv[2]; NP = int(sys.argv[3]) if len(sys.argv) > 3 else 8
NANC, N0, T = 547928.0, 6808096.0, 769519.0
L, CH, MU, R, N = 1340915910, 100_000, 3e-9, 5.51e-10, 633
g = np.log(N0 / NANC) / T
dem = msprime.Demography(); dem.add_population(name="p", initial_size=N0, growth_rate=g)
dem.add_population_parameters_change(time=T, initial_size=NANC, growth_rate=0, population="p")
nch = L // CH; last = L - nch * CH

def one(i):
    ln = CH if i < nch else last
    ts = msprime.sim_ancestry({"p": N}, demography=dem, sequence_length=ln, recombination_rate=R,
                              random_seed=REP * 1_000_003 + i + 1)
    ts = msprime.sim_mutations(ts, rate=MU, random_seed=REP * 1_000_003 + i + 1, model=msprime.BinaryMutationModel())
    return ts.allele_frequency_spectrum(polarised=False, span_normalise=False)

if __name__ == "__main__":
    idx = list(range(nch + (1 if last else 0)))
    with Pool(NP) as p:
        sfs = np.sum(p.map(one, idx, chunksize=20), axis=0)
    fold = np.rint(sfs[1:N + 1]).astype(np.int64)  # folded bins 1..633
    open(OUT, "w").write("\t".join(map(str, fold)) + "\n")
    print(f"rep {REP}: {len(idx)} chunks, S={fold.sum()}, singletons={fold[0]}")
