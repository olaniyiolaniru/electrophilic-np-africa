"""Compare the addition energy against the structural-count baseline outside the calibration.

The count baseline wins the within-series cross-validation reported by benchmark_descriptor.py.
This script asks the question that comparison cannot answer: how do the two descriptors behave on
compounds measured under a different protocol and never used to fit either model? It also resolves
the peptide-depletion benchmark by reaction family, so that the family carrying the released
quantitative model can be read separately from the families that do not.

Inputs (data/): calibration_complete.tsv
Inputs (out/):  sensitisation_benchmark_compounds.tsv
Output (out/):  external_descriptor_comparison.tsv, external_descriptor_predictions.tsv

Run:  python external_descriptor_comparison.py
Requires: numpy, pandas, scipy, rdkit
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
DATA = Path("data"); OUT = Path("out"); OUT.mkdir(exist_ok=True)
CORE = Chem.MolFromSmarts("[CX3]=[CX3][CX3]=[OX1]")
ALPHA_ALKYL = ["Amyl cinnamic aldehyde", "Hexyl cinnamic aldehyde",
               "\u03b1-Methyl cinnamic aldehyde"]


def counts_at(mol, match):
    """Carbon substituents at Calpha and Cbeta outside the core, and a ring indicator."""
    beta, alpha, carbonyl, _ = match
    core = set(match)
    n = lambda i: sum(1 for a in mol.GetAtomWithIdx(i).GetNeighbors()
                      if a.GetAtomicNum() == 6 and a.GetIdx() not in core)
    cyc = int(any(beta in r and alpha in r and carbonyl in r
                  for r in mol.GetRingInfo().AtomRings()))
    return n(alpha), n(beta), cyc


def features(smiles):
    """Count features and reaction family from a structure, locating the core by SMARTS."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None, None
    best, fam = None, None
    for match in m.GetSubstructMatches(CORE):
        f = counts_at(m, match)
        if best is None or f > best:
            best = f
            out = [a for a in m.GetAtomWithIdx(match[2]).GetNeighbors()
                   if a.GetIdx() not in set(match)]
            fam = ("ester" if any(a.GetAtomicNum() == 8 for a in out)
                   else "enal" if not out else "enone")
    return best, fam


def fit_counts():
    """Per-family least squares of log10 k(GSH) on the three count features."""
    cal = pd.read_csv(DATA / "calibration_complete.tsv", sep="\t")
    rows = []
    for _, r in cal.iterrows():
        m = Chem.MolFromSmiles(r.parent_smiles)
        core = {int(i) for i in str(r.core_atom_indices).split(";")}
        match = next((x for x in m.GetSubstructMatches(CORE) if set(x) == core), None)
        if match is None:
            continue
        a, b, c = counts_at(m, match)
        rows.append(dict(family=r.family, y=r.log10_kGSH, a=a, b=b, c=c))
    cf = pd.DataFrame(rows)
    models = {}
    for fam, g in cf.groupby("family"):
        X = np.column_stack([np.ones(len(g)), g.a, g.b, g.c])
        models[fam], *_ = np.linalg.lstsq(X, g.y.values, rcond=None)
    return models, cf


def main():
    models, cf = fit_counts()
    ext = pd.read_csv(OUT / "sensitisation_benchmark_compounds.tsv", sep="\t")
    ext = ext[(ext.status == "ok") & (ext.in_calibration == "no")].copy()

    feat = [features(s) for s in ext.environment]
    ext["alpha_count"] = [f[0][0] if f[0] else np.nan for f in feat]
    ext["beta_count"] = [f[0][1] if f[0] else np.nan for f in feat]
    ext["cyclic"] = [f[0][2] if f[0] else np.nan for f in feat]
    ext["reaction_family"] = [f[1] for f in feat]
    ext["count_prediction"] = [
        models[fam] @ np.array([1, *f[0]]) if f[0] and fam in models else np.nan
        for f, fam in zip(feat, ext.reaction_family)]
    ext = ext.rename(columns={"name": "compound", "cys_depl": "cysteine_depletion_percent"})
    keep = ["compound", "cas", "cysteine_depletion_percent", "reaction_family", "stratum",
            "dE_kcal", "alpha_count", "beta_count", "cyclic", "count_prediction"]
    ext[keep].to_csv(OUT / "external_descriptor_predictions.tsv", sep="\t", index=False)

    rec = []
    def add(scope, n, quantity, value, note=""):
        rec.append(dict(scope=scope, n=n, quantity=quantity, value=value, note=note))

    for lab, col in [("addition energy", "dE_kcal"), ("structural counts", "count_prediction")]:
        rho, pv = spearmanr(ext[col], ext.cysteine_depletion_percent)
        add("all compounds", len(ext), f"spearman rho, {lab}", round(float(rho), 3),
            "negative is the direction a faster predicted reaction requires"
            if col == "dE_kcal" else
            "positive is the direction a faster predicted reaction requires")
        add("all compounds", len(ext), f"p value, {lab}", round(float(pv), 3))
        add("all compounds", len(ext), f"distinct predicted values, {lab}",
            int(ext[col].nunique()))

    for v, g in ext.groupby("count_prediction"):
        if len(g) > 1:
            add("structural-count tie", len(g), "depletion span across tied compounds, points",
                round(float(g.cysteine_depletion_percent.max()
                            - g.cysteine_depletion_percent.min()), 1),
                "; ".join(g.compound))

    for fam, g in ext.groupby("reaction_family"):
        if len(g) >= 3:
            rho, pv = spearmanr(g.dE_kcal, g.cysteine_depletion_percent)
            add(fam, len(g), "spearman rho, addition energy", round(float(rho), 3))
            add(fam, len(g), "p value, addition energy", round(float(pv), 3))
        else:
            add(fam, len(g), "spearman rho, addition energy", None,
                "too few compounds for a coefficient")

    sub = ext[~ext.compound.isin(ALPHA_ALKYL)]
    rho, pv = spearmanr(sub.dE_kcal, sub.cysteine_depletion_percent)
    add("alpha-alkyl enals removed", len(sub), "spearman rho, addition energy",
        round(float(rho), 3), "the three compounds of the named approach-control failure")
    add("alpha-alkyl enals removed", len(sub), "p value, addition energy", round(float(pv), 3))
    rho2, pv2 = spearmanr(sub.count_prediction, sub.cysteine_depletion_percent)
    add("alpha-alkyl enals removed", len(sub), "spearman rho, structural counts",
        round(float(rho2), 3))

    pd.DataFrame(rec).to_csv(OUT / "external_descriptor_comparison.tsv", sep="\t", index=False)
    print(f"external_descriptor_comparison.tsv: {len(rec)} rows over {len(ext)} compounds")
    print(f"external_descriptor_predictions.tsv: {len(ext)} rows")


if __name__ == "__main__":
    main()
