"""A second null for the vocabulary overlap, holding each arm's vocabulary size fixed.

core_null_model.py asks what two samples of a single chemistry would share when each draws its
SITES from the pooled environment-frequency distribution. A sceptical reader can propose a
different explanation for a low Jaccard index: the two arms simply hold unequal numbers of
distinct environments, and an index that divides by the union is depressed by that asymmetry
alone. This script tests that explanation directly. It draws, for each arm, exactly as many
distinct environments as that arm is observed to hold, from the pooled vocabulary, with the
probability of an environment proportional to its pooled site frequency, and reports the Jaccard
index such draws produce.

Inputs (out/):  coconut_r2_all_fragments.tsv, chembl_r2_all_fragments.tsv, vocabulary_overlap.tsv
Output (out/):  vocabulary_size_null.tsv

Run:  python vocabulary_size_null.py
Requires: numpy, pandas
"""
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path("out")
DRAWS = 200
SEED = 20261229


def main():
    npd = pd.read_csv(OUT / "coconut_r2_all_fragments.tsv", sep="\t")
    syn = pd.read_csv(OUT / "chembl_r2_all_fragments.tsv", sep="\t")
    ov = pd.read_csv(OUT / "vocabulary_overlap.tsv", sep="\t").iloc[0]

    pooled = (pd.concat([npd[["fragment_smiles", "n_sites"]],
                         syn[["fragment_smiles", "n_sites"]]])
              .groupby("fragment_smiles", as_index=False).n_sites.sum())
    w = pooled.n_sites.to_numpy(dtype=float)
    w = w / w.sum()
    idx = np.arange(len(pooled))
    n_np, n_sy = len(npd), len(syn)

    rng = np.random.default_rng(SEED)
    jac = np.empty(DRAWS)
    shared = np.empty(DRAWS, dtype=int)
    for i in range(DRAWS):
        a = set(rng.choice(idx, size=n_np, replace=False, p=w).tolist())
        b = set(rng.choice(idx, size=n_sy, replace=False, p=w).tolist())
        inter = len(a & b)
        shared[i] = inter
        jac[i] = inter / len(a | b)

    obs_j = float(ov.jaccard_index)
    obs_s = int(ov.shared_environments)
    rows = [
        dict(quantity="pooled vocabulary", observed=len(pooled), null_mean=None, null_sd=None,
             null_min=None, null_max=None, draws=DRAWS,
             note="distinct environments in the union of the two arms"),
        dict(quantity="natural-product vocabulary held fixed at", observed=n_np, null_mean=None,
             null_sd=None, null_min=None, null_max=None, draws=DRAWS, note=""),
        dict(quantity="synthetic vocabulary held fixed at", observed=n_sy, null_mean=None,
             null_sd=None, null_min=None, null_max=None, draws=DRAWS, note=""),
        dict(quantity="shared environments", observed=obs_s, null_mean=float(shared.mean()),
             null_sd=float(shared.std(ddof=1)), null_min=int(shared.min()),
             null_max=int(shared.max()), draws=DRAWS,
             note="environments common to two size-matched frequency-weighted draws"),
        dict(quantity="jaccard index", observed=obs_j, null_mean=float(jac.mean()),
             null_sd=float(jac.std(ddof=1)), null_min=float(jac.min()),
             null_max=float(jac.max()), draws=DRAWS,
             note="unequal vocabulary sizes alone do not produce the observed index"),
        dict(quantity="draws at or below the observed jaccard index",
             observed=int((jac <= obs_j).sum()), null_mean=None, null_sd=None, null_min=None,
             null_max=None, draws=DRAWS, note=""),
    ]
    pd.DataFrame(rows).to_csv(OUT / "vocabulary_size_null.tsv", sep="\t", index=False)
    print(f"vocabulary_size_null.tsv written over {DRAWS} draws")
    print(f"  observed Jaccard {obs_j:.3f} against null mean {jac.mean():.3f} "
          f"(range {jac.min():.3f} to {jac.max():.3f})")
    print(f"  observed shared {obs_s:,} against null mean {shared.mean():,.0f}")
    print(f"  draws at or below the observed index: {int((jac <= obs_j).sum())} of {DRAWS}")


if __name__ == "__main__":
    main()
