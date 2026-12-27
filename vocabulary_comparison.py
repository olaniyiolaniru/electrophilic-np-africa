# -*- coding: utf-8 -*-
"""Compare the local reactive-environment vocabularies of two collections.

Motif prevalence records which functional groups each kind of chemistry uses. This script asks
the sharper question: of the distinct radius-2 environments each collection actually occupies,
how many are common to both, what share of the reacting sites those common environments carry,
and how concentrated each vocabulary is. Two environments are the same when their canonical
SMILES agree, which is the identity the descriptor itself uses.

Both bases are reported, because they answer different questions and differ materially:

  full        every environment the collection occupies. This is the basis for any statement
              about the structure of reactive chemical space.
  uncomputed  the environments the deposited energy library does not already cover. This is
              the basis for any statement about what it would cost to extend the library,
              and it excludes by construction the most frequent environments.

Inputs:   out/{label}_r2_all_fragments.tsv for each collection, giving fragment_smiles,
          n_sites and already_computed
Outputs:  out/vocabulary_overlap.tsv, out/vocabulary_concentration.tsv

Run:  python vocabulary_comparison.py natural_r2_all_fragments.tsv synthetic_r2_all_fragments.tsv
Requires: numpy, pandas
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
TOP_K = (100, 500, 1000, 2000, 5000)


def load(path):
    d = pd.read_csv(path, sep="\t")
    if "already_computed" not in d.columns:
        raise SystemExit(f"{path} predates the full-vocabulary output; re-run the enumeration")
    return d


def counts(d, basis):
    sub = d if basis == "full" else d[d.already_computed == "no"]
    return dict(zip(sub.fragment_smiles, sub.n_sites))


def concentration(c, collection, basis):
    v = np.sort(np.array(list(c.values())))[::-1]
    total = v.sum()
    rows = [dict(collection=collection, basis=basis, top_k=k,
                 percent_of_vocabulary=round(100 * k / len(v), 2),
                 percent_of_sites=round(float(100 * v[:k].sum() / total), 2))
            for k in TOP_K if k <= len(v)]
    return rows, float(100 * (v == 1).mean())


def overlap(npc, syc, basis):
    common = set(npc) & set(syc)
    union = set(npc) | set(syc)
    ns, ss = sum(npc.values()), sum(syc.values())
    return dict(basis=basis,
                np_environments=len(npc), synthetic_environments=len(syc),
                shared_environments=len(common),
                shared_percent_of_np=round(100 * len(common) / len(npc), 2),
                shared_percent_of_synthetic=round(100 * len(common) / len(syc), 2),
                jaccard_index=round(len(common) / len(union), 4),
                unique_to_np=len(set(npc) - common),
                unique_to_synthetic=len(set(syc) - common),
                shared_share_of_np_sites=round(100 * sum(npc[k] for k in common) / ns, 2),
                shared_share_of_synthetic_sites=round(
                    100 * sum(syc[k] for k in common) / ss, 2),
                np_sites=int(ns), synthetic_sites=int(ss))


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    npd, syd = load(sys.argv[1]), load(sys.argv[2])

    ov, conc = [], []
    for basis in ("full", "uncomputed"):
        npc, syc = counts(npd, basis), counts(syd, basis)
        row = overlap(npc, syc, basis)
        rn, sing_n = concentration(npc, "natural products", basis)
        rs, sing_s = concentration(syc, "bioactive synthetic", basis)
        row["np_singleton_percent"] = round(sing_n, 2)
        row["synthetic_singleton_percent"] = round(sing_s, 2)
        ov.append(row)
        conc += rn + rs

    ovd = pd.DataFrame(ov)
    ovd.to_csv(OUT / "vocabulary_overlap.tsv", sep="\t", index=False)
    pd.DataFrame(conc).to_csv(OUT / "vocabulary_concentration.tsv", sep="\t", index=False)

    for r in ov:
        print(f"\n--- {r['basis'].upper()} vocabularies")
        print(f"  natural-product environments  {r['np_environments']:>7,}  "
              f"over {r['np_sites']:>8,} sites")
        print(f"  synthetic environments        {r['synthetic_environments']:>7,}  "
              f"over {r['synthetic_sites']:>8,} sites")
        print(f"  common to both                {r['shared_environments']:>7,}  "
              f"Jaccard {r['jaccard_index']:.3f}")
        print(f"    share of the NP vocabulary        {r['shared_percent_of_np']:5.1f}%")
        print(f"    share of the synthetic vocabulary {r['shared_percent_of_synthetic']:5.1f}%")
        print(f"    share of NP sites they hold       "
              f"{r['shared_share_of_np_sites']:5.1f}%")
        print(f"    share of synthetic sites they hold"
              f" {r['shared_share_of_synthetic_sites']:5.1f}%")
        print(f"  singletons: {r['np_singleton_percent']:.1f}% of the NP vocabulary, "
              f"{r['synthetic_singleton_percent']:.1f}% of the synthetic")
    print("\nwritten to vocabulary_overlap.tsv and vocabulary_concentration.tsv")


if __name__ == "__main__":
    main()
