"""Check the semiempirical addition energy against a hybrid density-functional reference.

method_sensitivity.py varies the Hamiltonian and the solvation treatment, but every variant it
tests is semiempirical, so it establishes internal stability rather than accuracy. This stage
compares the deposited GFN2-xTB addition energies for the enone family against single-point
wB97X-D/6-31+G** energies with Poisson-Boltzmann water, evaluated on the same GFN2-optimised
geometries, and asks three questions: whether the two levels agree on the value, whether they
agree on the ordering, and whether recalibrating the measured rate constants on the
density-functional energies changes the fit the article reports.

The reference energies are deposited in data/dft_reference_energies.tsv so that the comparison can
be re-checked without a licensed quantum-chemistry program, and the geometries and keyword blocks
they came from are in data/dft_inputs/, one file per structure, so the single points can be
recomputed in Jaguar or translated to another program. Regenerating them from scratch needs a
quantum-chemistry program; every other step here is offline arithmetic.

Inputs (data/): dft_reference_energies.tsv, calibration_energies.tsv, calibration_complete.tsv,
                dft_inputs/<job>.in (geometries and keywords, read by no script)
Output (out/):  dft_reference_check.tsv, dft_reference_sites.tsv

Run:  python dft_reference_check.py
Requires: numpy, pandas, scipy
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr

DATA = Path("data"); OUT = Path("out"); OUT.mkdir(exist_ok=True)
HARTREE_KCAL = 627.5095


def main():
    ref = pd.read_csv(DATA / "dft_reference_energies.tsv", sep="\t").set_index("job")
    ce = pd.read_csv(DATA / "calibration_energies.tsv", sep="\t")
    cc = pd.read_csv(DATA / "calibration_complete.tsv", sep="\t")
    en = ce[ce.family.eq("enone")].merge(
        cc[["site_id", "compound", "log10_kGSH"]], on="site_id", how="left")

    rows = []
    for _, r in en.iterrows():
        jobs = [r.electrophile_job, r.adduct_job, r.thiolate_job]
        if any(j not in ref.index for j in jobs):
            continue
        if any(pd.isna(ref.loc[j, "dft_hartree"]) for j in jobs):
            continue
        e, a, t = (ref.loc[j, "dft_hartree"] for j in jobs)
        dft = (a - e - t) * HARTREE_KCAL
        g, ga, gt = (ref.loc[j, "gfn2_hartree"] for j in jobs)
        gfn = (ga - g - gt) * HARTREE_KCAL
        rows.append(dict(compound=r.compound, fragment_smiles=r.fragment_smiles,
                         log10_kGSH=r.log10_kGSH, dE_gfn2_kcal=round(gfn, 3),
                         dE_dft_kcal=round(dft, 3),
                         difference_kcal=round(dft - gfn, 3)))
    sites = pd.DataFrame(rows)
    sites.to_csv(OUT / "dft_reference_sites.tsv", sep="\t", index=False)

    frag = sites.drop_duplicates("fragment_smiles")
    rec = []
    def add(q, v, note=""):
        rec.append(dict(quantity=q, value=v, note=note))

    add("distinct enone environments compared", len(frag))
    add("calibrants they stand for", len(sites))
    add("GFN2 range, kcal/mol",
        f"{frag.dE_gfn2_kcal.min():.2f} to {frag.dE_gfn2_kcal.max():.2f}")
    add("wB97X-D range, kcal/mol",
        f"{frag.dE_dft_kcal.min():.2f} to {frag.dE_dft_kcal.max():.2f}")
    add("mean signed difference, kcal/mol", round(float(frag.difference_kcal.mean()), 2),
        "density functional minus semiempirical")
    add("mean absolute difference, kcal/mol",
        round(float(frag.difference_kcal.abs().mean()), 2))
    r, p = pearsonr(frag.dE_gfn2_kcal, frag.dE_dft_kcal)
    add("pearson r between the two levels", round(float(r), 3))
    add("p value, pearson", f"{p:.2e}")
    rho, prho = spearmanr(frag.dE_gfn2_kcal, frag.dE_dft_kcal)
    add("spearman rho between the two levels", round(float(rho), 3))
    add("p value, spearman", f"{prho:.2e}")

    for lab, col in [("GFN2-xTB", "dE_gfn2_kcal"), ("wB97X-D", "dE_dft_kcal")]:
        x = sites[col].to_numpy(float); y = sites.log10_kGSH.to_numpy(float)
        A = np.column_stack([np.ones(len(x)), x])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        pred = A @ coef
        r2 = 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()
        add(f"calibration r2 on {lab}", round(float(r2), 3),
            f"slope {coef[1]:.4f} log units per kcal/mol")

    pd.DataFrame(rec).to_csv(OUT / "dft_reference_check.tsv", sep="\t", index=False)
    print(f"dft_reference_check.tsv: {len(rec)} rows over {len(frag)} environments")
    for d in rec:
        print(f"  {d['quantity']:42s} {d['value']}")


if __name__ == "__main__":
    main()
