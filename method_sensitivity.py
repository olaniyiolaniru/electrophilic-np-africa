"""Recompute the calibration descriptor under other Hamiltonians and solvation models, and
refit, to establish which part of the calibration depends on the choice of method.

The descriptor is an energy change for adding an anion to a neutral molecule, so a reader is
entitled to ask how much of it is the semiempirical Hamiltonian and how much the implicit
solvation of a localised anion. The calibration answers the question structurally: it is a
linear free-energy relationship fitted inside a reaction family, so any error constant within
a family is absorbed by that family's intercept and only the part that varies between
compounds can affect the fit. This script measures that part.

Every unique species of the 36-compound calibration set is recomputed under

    GFN2-xTB, ALPB water    the deposited setting, repeated here as the reference
    GFN1-xTB, ALPB water    a different semiempirical Hamiltonian
    GFN2-xTB, GBSA water    a different implicit solvation model
    GFN2-xTB, gas phase     no solvation at all, which bounds the solvation contribution

using the same three ETKDGv3 seeds, the same convergence criterion and the same acceptance
test as the deposited protocol. Each variant is then refitted per family with the same
estimator and the same two cross-validation schemes as the released model, so slope, intercept,
r squared, leave-one-out and fragment-group Q squared are directly comparable across methods.

Run:  python method_sensitivity.py
Inputs (data/): calibration_complete.tsv
Outputs (out/): method_sensitivity_energies.tsv, method_sensitivity_calibrations.tsv,
                method_sensitivity_agreement.tsv
Environment: set XTB_EXE to the xtb executable (xtb 6.7.1). Requires numpy, pandas, scipy, rdkit, xtb.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib, json, os, re, subprocess, sys
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from scipy.stats import pearsonr, spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from model_and_selection import fit_families

RDLogger.DisableLog("rdApp.warning")
DATA = Path("data"); OUT = Path("out")
RECORDS = OUT / "method_records"
XTB = os.environ.get("XTB_EXE", "xtb")
H = 627.5095
REFERENCE = "GFN2-xTB, ALPB water"
VARIANTS = {
    REFERENCE: ["--gfn", "2", "--alpb", "water"],
    "GFN1-xTB, ALPB water": ["--gfn", "1", "--alpb", "water"],
    "GFN2-xTB, GBSA water": ["--gfn", "2", "--gbsa", "h2o"],
    "GFN2-xTB, gas phase": ["--gfn", "2"],
}
ENV = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
           OPENBLAS_NUM_THREADS="1", OMP_STACKSIZE="256M")


def tag(variant):
    return re.sub(r"[^a-z0-9]+", "_", variant.lower()).strip("_")


def species_job(args):
    """Optimise one species under one variant from three seeds, as the deposited protocol does."""
    smiles, variant = args
    k = hashlib.sha256(smiles.encode()).hexdigest()[:20]
    path = RECORDS / tag(variant) / k
    path.mkdir(parents=True, exist_ok=True)
    meta = path / "result.json"
    if meta.exists():
        return json.loads(meta.read_text(encoding="utf-8"))
    base = Chem.AddHs(Chem.MolFromSmiles(smiles))
    charge = Chem.GetFormalCharge(base)
    result = dict(key=k, smiles=smiles, charge=charge, method=variant, conformers=[])
    for seed in (42, 43, 44):
        wd = path / f"seed{seed}"; wd.mkdir(exist_ok=True)
        m = Chem.Mol(base)
        p = AllChem.ETKDGv3(); p.randomSeed = seed
        if AllChem.EmbedMolecule(m, p) != 0:
            p.useRandomCoords = True
            if AllChem.EmbedMolecule(m, p) != 0:
                result["conformers"].append(dict(seed=seed, status="embedding_failed")); continue
        try:
            AllChem.MMFFOptimizeMolecule(m, maxIters=500)
        except Exception:
            pass
        Chem.MolToXYZFile(m, str(wd / "input.xyz"))
        cmd = [XTB, "input.xyz", "--opt", "tight", *VARIANTS[variant],
               "--chrg", str(charge), "--uhf", "0"]
        (wd / "command.json").write_text(json.dumps(cmd))
        try:
            r = subprocess.run(cmd, cwd=wd, env=ENV, capture_output=True, text=True,
                               encoding="utf-8", errors="replace", timeout=300)
        except subprocess.TimeoutExpired:
            result["conformers"].append(dict(seed=seed, status="timeout")); continue
        (wd / "stdout.log").write_text(r.stdout, encoding="utf-8")
        energies = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", r.stdout)
        ok = (r.returncode == 0 and "GEOMETRY OPTIMIZATION CONVERGED" in r.stdout
              and bool(energies) and (wd / "xtbopt.xyz").exists())
        status = "converged" if ok else "optimization_failed"
        if ok:
            lines = (wd / "xtbopt.xyz").read_text().splitlines()[2:]
            xyz = np.array([[float(x) for x in l.split()[1:4]] for l in lines if len(l.split()) == 4])
            pt = Chem.GetPeriodicTable()
            for b in m.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                radii = (pt.GetRcovalent(m.GetAtomWithIdx(i).GetAtomicNum())
                         + pt.GetRcovalent(m.GetAtomWithIdx(j).GetAtomicNum()))
                if np.linalg.norm(xyz[i] - xyz[j]) > 1.35 * radii:
                    status = "connectivity_changed"; break
        result["conformers"].append(dict(seed=seed, status=status,
                                         energy_hartree=float(energies[-1]) if energies else None))
    good = [c for c in result["conformers"] if c["status"] == "converged"]
    result["status"] = "ok" if good else "failed"
    result["energy_hartree"] = min([c["energy_hartree"] for c in good], default=None)
    meta.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def main():
    cal = pd.read_csv(DATA / "calibration_complete.tsv", sep="\t")
    species = sorted(set(cal.fragment_smiles) | set(cal.adduct_smiles) | {"C[S-]"})
    work = [(s, v) for v in VARIANTS for s in species]
    print(f"{len(species)} unique species under {len(VARIANTS)} variants: {len(work)} optimisations",
          flush=True)
    energies, failures = {}, 0
    with ProcessPoolExecutor(max_workers=6) as pool:
        futures = {pool.submit(species_job, w): w for w in work}
        for n, f in enumerate(as_completed(futures), 1):
            r = f.result()
            energies[(r["smiles"], r["method"])] = r
            if r["status"] != "ok":
                failures += 1
                print(f"  failed: {r['smiles']} under {r['method']}", flush=True)
            if n % 50 == 0:
                print(f"  {n} / {len(work)}", flush=True)
    print(f"{failures} species failed to converge", flush=True)

    rows = []
    for variant in VARIANTS:
        thiolate = energies[("C[S-]", variant)]["energy_hartree"]
        for r in cal.itertuples():
            e, p = energies[(r.fragment_smiles, variant)], energies[(r.adduct_smiles, variant)]
            ok = e["status"] == p["status"] == "ok" and thiolate is not None
            rows.append(dict(calibrant_id=r.calibrant_id, compound=r.compound, family=r.family,
                             fragment_smiles=r.fragment_smiles, log10_kGSH=r.log10_kGSH,
                             method=variant, status="ok" if ok else "failed",
                             dE_kcal=(H * (p["energy_hartree"] - e["energy_hartree"] - thiolate)
                                      if ok else np.nan)))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "method_sensitivity_energies.tsv", sep="\t", index=False)

    fits = []
    for variant in VARIANTS:
        sub = frame[(frame.method == variant) & frame.dE_kcal.notna()]
        diag, _ = fit_families(sub)
        diag.insert(0, "method", variant)
        fits.append(diag)
    fits = pd.concat(fits, ignore_index=True)
    keep = ["method", "family", "n", "unique_fragments", "r2", "slope", "intercept",
            "loo_q2", "fragment_group_q2", "fragment_group_rmse", "energy_min", "energy_max"]
    fits[keep].round(4).to_csv(OUT / "method_sensitivity_calibrations.tsv", sep="\t", index=False)

    agree = []
    ref = frame[frame.method == REFERENCE].set_index("calibrant_id").dE_kcal
    for variant in VARIANTS:
        if variant == REFERENCE:
            continue
        other = frame[frame.method == variant].set_index("calibrant_id").dE_kcal
        for family in ["all"] + sorted(cal.family.unique()):
            ids = (cal.calibrant_id if family == "all"
                   else cal[cal.family == family].calibrant_id).tolist()
            a, b = ref.loc[ids].values, other.loc[ids].values
            good = ~(np.isnan(a) | np.isnan(b))
            a, b = a[good], b[good]
            if len(a) < 4:
                continue
            agree.append(dict(
                method=variant, family=family, n=len(a),
                mean_shift_kcal=round(float(np.mean(b - a)), 3),
                sd_of_shift_kcal=round(float(np.std(b - a, ddof=1)), 3),
                max_abs_shift_kcal=round(float(np.max(np.abs(b - a))), 3),
                pearson_r=round(float(pearsonr(a, b)[0]), 4),
                spearman_rho=round(float(spearmanr(a, b)[0]), 4)))
    pd.DataFrame(agree).to_csv(OUT / "method_sensitivity_agreement.tsv", sep="\t", index=False)

    print("written: method_sensitivity_energies.tsv, method_sensitivity_calibrations.tsv, "
          "method_sensitivity_agreement.tsv", flush=True)
    print(fits[["method", "family", "r2", "fragment_group_q2", "slope"]].round(3).to_string(index=False),
          flush=True)


if __name__ == "__main__":
    main()
