# -*- coding: utf-8 -*-
"""Absolute counts and confidence intervals for each motif enrichment ratio.

The motif comparison reports, for every motif, the percentage of structures carrying it in each
collection and the ratio between those percentages. A ratio alone says nothing about how firmly
it is established, so this script recovers the underlying counts and attaches a 95% interval
computed on the log of the ratio of the two proportions. Motifs resting on few structures are
then visible as such rather than reading alongside the well-supported ones.

Inputs:   out/motif_enrichment_vs_synthetic.tsv, giving motif_id with the percentage of each
          collection carrying the motif and the ratio between them; the two collection sizes
          are given on the command line
Outputs:  out/motif_enrichment_intervals.tsv

Run:  python motif_enrichment_intervals.py <natural-product records> <synthetic records>
Requires: numpy, pandas
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
SRC = "motif_enrichment_vs_synthetic.tsv"
Z = 1.959963984540054          # two-sided 95%


def interval(a, n1, c, n2):
    """Wald interval on the log ratio of two proportions, a/n1 against c/n2."""
    if a < 1 or c < 1:
        return np.nan, np.nan
    se = np.sqrt(1 / a - 1 / n1 + 1 / c - 1 / n2)
    centre = np.log((a / n1) / (c / n2))
    return tuple(np.exp(centre + np.array([-Z, Z]) * se))


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    n_np, n_sy = int(sys.argv[1]), int(sys.argv[2])
    enr = pd.read_csv(OUT / SRC, sep="\t")

    # counts come from the prevalence tables, not from the rounded percentages, so that this
    # table and the prevalence tables cannot disagree
    def _counts(label):
        f = OUT / f"{label}_r2_motif_prevalence.tsv"
        if not f.is_file():
            return {}
        d = pd.read_csv(f, sep="\t")
        return dict(zip(d.motif_id, d.n_compound_hits))

    np_counts, sy_counts = _counts("coconut"), _counts("chembl")

    rows = []
    for r in enr.itertuples():
        a = np_counts.get(r.motif_id, r.natural_products_pct / 100 * n_np)
        c = sy_counts.get(r.motif_id, r.synthetic_pct / 100 * n_sy)
        lo, hi = interval(a, n_np, c, n_sy)
        rows.append(dict(motif_id=r.motif_id,
                         natural_products_n=int(round(a)), synthetic_n=int(round(c)),
                         natural_products_pct=round(100 * a / n_np, 3),
                         synthetic_pct=round(100 * c / n_sy, 3),
                         ratio=round(float((a / n_np) / (c / n_sy)), 2) if c else float("nan"),
                         ratio_ci_low=round(float(lo), 2) if lo == lo else np.nan,
                         ratio_ci_high=round(float(hi), 2) if hi == hi else np.nan))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "motif_enrichment_intervals.tsv", sep="\t", index=False)
    print(out.to_string(index=False))
    print(f"\n{len(out)} motifs written to motif_enrichment_intervals.tsv")
    thin = out[(out.natural_products_n < 100) | (out.synthetic_n < 100)]
    if len(thin):
        print("resting on fewer than 100 structures in one collection: "
              + ", ".join(thin.motif_id))


if __name__ == "__main__":
    main()
