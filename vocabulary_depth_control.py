# -*- coding: utf-8 -*-
"""Depth-control the vocabulary comparison.

Counting distinct environments from two collections that differ in the number of sampled sites
is not a comparison, because vocabulary size grows sublinearly with sampling depth. The
natural-product pool holds 2.94 times the sites of the synthetic pool, which is the very ratio
the motif analysis reports, so the raw environment counts are confounded by that factor.

This script removes the confound three ways and reports all of them beside the raw figures:

  rarefaction        repeated seeded draws of the natural-product site pool down to the
                     synthetic site count, giving vocabulary size and Jaccard at matched depth
  intensive measure  environments per thousand sites, which is depth-free by construction
  abundance filter   Jaccard recomputed over environments seen at least k times in their own
                     collection, which removes the singleton tail that depth most affects

Inputs:   out/{label}_r2_all_fragments.tsv for each collection
Outputs:  out/vocabulary_depth_control.tsv, out/vocabulary_rarefaction_curve.tsv

Run:  python vocabulary_depth_control.py natural_all_fragments.tsv synthetic_all_fragments.tsv
Requires: numpy, pandas
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
DRAWS = 50
SEED = 42
K_VALUES = (1, 2, 3, 5, 10, 25)


def site_pool(df):
    """Expand a per-environment count table into the vector of sites it represents."""
    return np.repeat(df.fragment_smiles.to_numpy(), df.n_sites.to_numpy())


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a or b) else float("nan")


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    npd = pd.read_csv(sys.argv[1], sep="\t")
    syd = pd.read_csv(sys.argv[2], sep="\t")

    np_sites, sy_sites = int(npd.n_sites.sum()), int(syd.n_sites.sum())
    np_vocab, sy_vocab = len(npd), len(syd)
    sy_env = set(syd.fragment_smiles)
    rng = np.random.default_rng(SEED)
    pool = site_pool(npd)

    rows = []
    # ---- raw, for reference
    shared_raw = len(set(npd.fragment_smiles) & sy_env)
    rows.append(dict(basis="raw, unmatched depth", np_sites=np_sites, np_environments=np_vocab,
                     synthetic_sites=sy_sites, synthetic_environments=sy_vocab,
                     shared_environments=shared_raw,
                     jaccard=round(jaccard(npd.fragment_smiles, sy_env), 4),
                     np_env_per_1000_sites=round(1000 * np_vocab / np_sites, 2),
                     synthetic_env_per_1000_sites=round(1000 * sy_vocab / sy_sites, 2)))

    # ---- rarefied to the synthetic depth
    sizes, jacs, shares = [], [], []
    sy_counts = dict(zip(syd.fragment_smiles, syd.n_sites))
    for _ in range(DRAWS):
        draw = rng.choice(pool, size=sy_sites, replace=False)
        env, cnt = np.unique(draw, return_counts=True)
        sizes.append(len(env))
        jacs.append(jaccard(env, sy_env))
        common = set(env) & sy_env
        shares.append(100 * cnt[np.isin(env, list(common))].sum() / sy_sites)
    rows.append(dict(basis=f"rarefied to synthetic depth, {DRAWS} draws",
                     np_sites=sy_sites, np_environments=int(round(np.mean(sizes))),
                     np_environments_sd=round(float(np.std(sizes)), 1),
                     synthetic_sites=sy_sites, synthetic_environments=sy_vocab,
                     jaccard=round(float(np.mean(jacs)), 4),
                     jaccard_sd=round(float(np.std(jacs)), 4),
                     np_shared_share_of_sites=round(float(np.mean(shares)), 2),
                     np_env_per_1000_sites=round(1000 * float(np.mean(sizes)) / sy_sites, 2),
                     synthetic_env_per_1000_sites=round(1000 * sy_vocab / sy_sites, 2)))
    pd.DataFrame(rows).to_csv(OUT / "vocabulary_depth_control.tsv", sep="\t", index=False)

    # ---- abundance-filtered Jaccard, which removes the singleton tail depth most affects
    kr = []
    for k in K_VALUES:
        a = set(npd.loc[npd.n_sites >= k, "fragment_smiles"])
        b = set(syd.loc[syd.n_sites >= k, "fragment_smiles"])
        share_np = 100 * npd.loc[npd.fragment_smiles.isin(a & b), "n_sites"].sum() / np_sites
        share_sy = 100 * syd.loc[syd.fragment_smiles.isin(a & b), "n_sites"].sum() / sy_sites
        kr.append(dict(min_sites_k=k, np_environments=len(a), synthetic_environments=len(b),
                       shared=len(a & b), jaccard=round(jaccard(a, b), 4),
                       shared_share_of_np_sites=round(share_np, 2),
                       shared_share_of_synthetic_sites=round(share_sy, 2)))
    kdf = pd.DataFrame(kr)

    # ---- rarefaction curve for the supporting figure
    curve = []
    for frac in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        n = int(frac * np_sites)
        d = rng.choice(pool, size=n, replace=False)
        curve.append(dict(collection="natural products", sites=n,
                          environments=int(len(np.unique(d)))))
        m = int(frac * sy_sites)
        d2 = rng.choice(site_pool(syd), size=m, replace=False)
        curve.append(dict(collection="bioactive synthetic", sites=m,
                          environments=int(len(np.unique(d2)))))
    cdf = pd.DataFrame(curve)
    pd.concat([cdf.assign(table="rarefaction"), kdf.assign(table="abundance_filter")],
              ignore_index=True).to_csv(OUT / "vocabulary_rarefaction_curve.tsv",
                                        sep="\t", index=False)
    kdf.to_csv(OUT / "vocabulary_abundance_filter.tsv", sep="\t", index=False)

    print(f"natural-product sites {np_sites:,}  environments {np_vocab:,}  "
          f"{1000*np_vocab/np_sites:.2f} per 1,000 sites")
    print(f"synthetic sites       {sy_sites:,}  environments {sy_vocab:,}  "
          f"{1000*sy_vocab/sy_sites:.2f} per 1,000 sites")
    print(f"\nrarefied to {sy_sites:,} sites over {DRAWS} draws:")
    print(f"  natural-product environments {np.mean(sizes):,.0f} "
          f"(sd {np.std(sizes):.1f}) against {sy_vocab:,} synthetic")
    print(f"  Jaccard {np.mean(jacs):.4f} (sd {np.std(jacs):.4f})")
    print(f"  shared share of the rarefied natural-product sites {np.mean(shares):.1f}%")
    print("\nabundance-filtered Jaccard")
    print(kdf.to_string(index=False))


if __name__ == "__main__":
    main()
