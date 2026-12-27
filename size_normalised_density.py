# -*- coding: utf-8 -*-
"""Test whether the difference in reacting-site density between the two collections is a
molecular-size effect.

A larger molecule offers more places for a motif to sit, so a raw count of reacting sites per
structure can separate two collections simply because the structures of one are bigger. This
script normalises the count by heavy-atom number, overall and within bands of molecular size,
using independent fixed-seed samples from each collection. No quantum calculation is performed.

Inputs:   the natural-product export and the size-matched synthetic sample, both given on the
          command line as comma-separated files carrying a SMILES column
Outputs:  out/size_normalised_density.tsv

Run:  python size_normalised_density.py natural_products.csv synthetic_sample.csv [n]
Requires: numpy, pandas, rdkit
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

# the same conjugated-carbonyl core and flavonol exclusion as the site enumeration
CORE = Chem.MolFromSmarts("[CX3]=[CX3][CX3]=[OX1]")
FLAVONOL = Chem.MolFromSmarts("[OX2;R]C=C([OX2H1])C(=O)")
BANDS = [(0, 20), (20, 25), (25, 30), (30, 35), (35, 45), (45, 10 ** 6)]
SEED = 42


def read_sample(path, n):
    """A fixed-seed sample of SMILES from an export carrying any of the usual column names."""
    cols = pd.read_csv(path, nrows=0).columns.tolist()
    col = next((c for c in ("canonical_smiles", "smiles", "SMILES") if c in cols), None)
    if col is None:
        raise SystemExit(f"no SMILES column in {path}: {cols[:12]}")
    series = pd.read_csv(path, usecols=[col])[col].dropna().astype(str)
    idx = np.random.default_rng(SEED).permutation(len(series))[:n]
    return series.iloc[idx].tolist()


def profile(smiles):
    """Heavy-atom count, ring count and enumerated site count for each parsed structure."""
    heavy, rings, sites = [], [], []
    for smi in smiles:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        heavy.append(m.GetNumHeavyAtoms())
        rings.append(m.GetRingInfo().NumRings())
        sites.append(0 if m.HasSubstructMatch(FLAVONOL)
                     else len(m.GetSubstructMatches(CORE)))
    return np.array(heavy), np.array(rings), np.array(sites)


def rows_for(label, heavy, rings, sites):
    out = [dict(collection=label, band="all", n_structures=len(heavy),
                mean_heavy_atoms=round(float(heavy.mean()), 2),
                mean_rings=round(float(rings.mean()), 2),
                sites_per_structure=round(float(sites.mean()), 4),
                sites_per_100_heavy_atoms=round(float(100 * sites.sum() / heavy.sum()), 4),
                percent_with_a_site=round(float(100 * (sites > 0).mean()), 2))]
    for lo, hi in BANDS:
        m = (heavy >= lo) & (heavy < hi)
        band = f"{lo}-{hi}" if hi < 10 ** 6 else f"{lo}+"
        out.append(dict(collection=label, band=band, n_structures=int(m.sum()),
                        mean_heavy_atoms=round(float(heavy[m].mean()), 2) if m.any() else np.nan,
                        mean_rings=round(float(rings[m].mean()), 2) if m.any() else np.nan,
                        sites_per_structure=round(float(sites[m].mean()), 4) if m.any() else np.nan,
                        sites_per_100_heavy_atoms=round(
                            float(100 * sites[m].sum() / max(heavy[m].sum(), 1)), 4),
                        percent_with_a_site=round(float(100 * (sites[m] > 0).mean()), 2)
                        if m.any() else np.nan))
    return out


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 60000
    hn, rn, sn = profile(read_sample(sys.argv[1], n))
    hs, rs, ss = profile(read_sample(sys.argv[2], n))

    table = pd.DataFrame(rows_for("natural products", hn, rn, sn)
                         + rows_for("bioactive synthetic", hs, rs, ss))
    table.to_csv(OUT / "size_normalised_density.tsv", sep="\t", index=False)

    raw = sn.mean() / ss.mean()
    norm = (sn.sum() / hn.sum()) / (ss.sum() / hs.sum())
    print(f"natural products     {len(hn):,} parsed   "
          f"{hn.mean():.2f} heavy atoms   {100*sn.sum()/hn.sum():.3f} sites/100 heavy atoms")
    print(f"bioactive synthetic  {len(hs):,} parsed   "
          f"{hs.mean():.2f} heavy atoms   {100*ss.sum()/hs.sum():.3f} sites/100 heavy atoms")
    print(f"\nratio of sites per structure        {raw:.2f}")
    print(f"ratio after size normalisation      {norm:.2f}")
    print(f"heavy-atom ratio between collections {hn.mean()/hs.mean():.2f}")
    print("\nsize-normalised ratio within each band")
    for lo, hi in BANDS:
        a = (hn >= lo) & (hn < hi)
        b = (hs >= lo) & (hs < hi)
        da = sn[a].sum() / max(hn[a].sum(), 1)
        db = ss[b].sum() / max(hs[b].sum(), 1)
        band = f"{lo}-{hi}" if hi < 10 ** 6 else f"{lo}+"
        print(f"  {band:>9}  {da/db if db else float('nan'):.2f}")
    print(f"\nwritten to {(OUT / 'size_normalised_density.tsv').name}")


if __name__ == "__main__":
    main()
