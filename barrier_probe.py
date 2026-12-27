"""Probe the approach coordinate of thiolate addition, to separate the energy of the product
from the resistance met on the way to it.

The released descriptor is a reaction energy, dE = E(adduct) - E(electrophile) - E(CH3S-).
A reaction energy is blind to anything that raises the energy along the approach without
changing the energy of the product, which is what a substituent beside the reacting carbon
does. This script measures that resistance directly.

For every compound carrying a measured cysteine-peptide depletion and a computed site, the
forming C-S bond is scanned from the optimised adduct geometry outwards to 6.2 A as a relaxed
scan at GFN2-xTB with ALPB water, the same Hamiltonian, solvation model and program version
used for the descriptor. Two quantities are read from each profile:

  approach energy   E(r) - E(electrophile) - E(CH3S-) at fixed C-S separations, which measures
                    how far the pair has to climb to reach a given degree of bond formation
  path maximum      the highest point of the profile, reported with the separation at which it
                    occurs, so a profile with no maximum below 6.2 A is recorded as such

The scan runs on the radius-2 fragment the descriptor uses and, for the four cinnamaldehydes,
on the untruncated parent as well, which separates the effect of the truncation from the effect
of the substituent.

Run:  python barrier_probe.py
Inputs (out/): measured_set_energies.tsv, sensitisation_benchmark_compounds.tsv, quantum_records/
Outputs (out/): barrier_probe_profile.tsv, barrier_probe.tsv, barrier_probe_summary.tsv
Environment: set XTB_EXE to the xtb executable (xtb 6.7.1). Requires numpy, pandas, rdkit, scipy, xtb.
"""
from pathlib import Path
import json, os, re, subprocess, sys
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent))
from compute_fragment_energies import CORE, product, job, key as species_key

RDLogger.DisableLog("rdApp.warning")
OUT = Path("out")
JOBS = OUT / "quantum_records"
RECORDS = OUT / "barrier_records"
XTB = os.environ.get("XTB_EXE", "xtb")
H = 627.5095
RMAX, STEPS = 6.2, 45
SAMPLE_R = (2.2, 2.4, 2.6, 2.8, 3.0)
PARENTS = {"104-55-2": "cinnamaldehyde", "101-39-3": "alpha-methyl cinnamaldehyde",
           "122-40-7": "alpha-pentyl cinnamaldehyde", "101-86-0": "alpha-hexyl cinnamaldehyde"}
ENALS = ("104-55-2", "101-39-3", "122-40-7", "101-86-0", "5392-40-5", "2111-75-3")
ENV = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
           OPENBLAS_NUM_THREADS="1", OMP_STACKSIZE="512M")


def record(k):
    for home in (JOBS, RECORDS):
        p = home / k / "result.json"
        if p.is_file():
            return json.loads(p.read_text(encoding="utf-8")), home
    raise FileNotFoundError(k)


def best_geometry(k):
    """The accepted conformer of lowest energy, as symbols and coordinates."""
    res, home = record(k)
    good = [c for c in res["conformers"] if c["status"] == "converged"]
    if not good:
        return res, None, None, None
    seed = min(good, key=lambda c: c["energy_hartree"])["seed"]
    lines = (home / k / f"seed{seed}" / "xtbopt.xyz").read_text().splitlines()
    n = int(lines[0].split()[0])
    sym = [l.split()[0] for l in lines[2:2 + n]]
    xyz = np.array([[float(x) for x in l.split()[1:4]] for l in lines[2:2 + n]])
    return res, seed, sym, xyz


def thioether_bond(sym, xyz):
    """The S and the carbon it was added to: of the two carbons on sulfur, the thioether
    methyl carries three hydrogens and the carbon that was attacked carries fewer."""
    s = [i for i, e in enumerate(sym) if e == "S"]
    if len(s) != 1:
        raise ValueError(f"{len(s)} sulfur atoms")
    s = s[0]
    d = np.linalg.norm(xyz - xyz[s], axis=1)
    carbons = [i for i, e in enumerate(sym) if e == "C" and d[i] < 2.2]
    if len(carbons) != 2:
        raise ValueError(f"{len(carbons)} carbons bonded to sulfur")
    hydrogens = {c: sum(1 for j, e in enumerate(sym)
                        if e == "H" and np.linalg.norm(xyz[j] - xyz[c]) < 1.35) for c in carbons}
    return s, min(carbons, key=hydrogens.get)


def parent_adduct(smiles):
    """The adduct of the untruncated parent at its single conjugated-carbonyl site."""
    m = Chem.MolFromSmiles(smiles)
    hits = m.GetSubstructMatches(CORE)
    if len(hits) != 1:
        raise ValueError(f"{len(hits)} conjugated-carbonyl matches")
    mapped = Chem.Mol(m)
    for n, i in enumerate(hits[0]):
        mapped.GetAtomWithIdx(i).SetAtomMapNum(1001 + n)
    p = product(mapped)
    for a in p.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(p)


def scan(adduct_key, label):
    """Relaxed scan of the forming C-S bond outwards from the optimised adduct."""
    res, seed, sym, xyz = best_geometry(adduct_key)
    if seed is None:
        return None
    s, cb = thioether_bond(sym, xyz)
    r0 = float(np.linalg.norm(xyz[s] - xyz[cb]))
    wd = RECORDS / f"scan_{adduct_key}"
    wd.mkdir(parents=True, exist_ok=True)
    log = wd / "xtbscan.log"
    if not log.is_file():
        comment = label.encode("ascii", "replace").decode("ascii")
        with open(wd / "start.xyz", "w", encoding="ascii", errors="replace") as fh:
            fh.write(f"{len(sym)}\n{comment}, adduct record {adduct_key} seed {seed}\n")
            for e, (x, y, z) in zip(sym, xyz):
                fh.write(f"{e} {x:.10f} {y:.10f} {z:.10f}\n")
        (wd / "scan.inp").write_text(
            f"$constrain\n  force constant=1.0\n  distance: {cb + 1}, {s + 1}, {r0:.4f}\n"
            f"$scan\n  1: {r0:.4f}, {RMAX:.4f}, {STEPS}\n$end\n")
        cmd = [XTB, "start.xyz", "--gfn", "2", "--opt", "--alpb", "water",
               "--chrg", str(res["charge"]), "--uhf", "0", "--input", "scan.inp"]
        (wd / "command.json").write_text(json.dumps(cmd))
        r = subprocess.run(cmd, cwd=wd, env=ENV, capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=7200)
        (wd / "stdout.log").write_text(r.stdout, encoding="utf-8")
        if not log.is_file():
            return None
    energies = [float(x) for x in re.findall(r"energy:\s*(-?\d+\.\d+)", log.read_text())]
    if len(energies) != STEPS:
        return None
    return np.linspace(r0, RMAX, STEPS), np.array(energies), r0


def main():
    RECORDS.mkdir(parents=True, exist_ok=True)
    # the parent species this probe needs are its own records, not part of the deposited
    # quantum archive of the main analysis, so they are written beside the scans
    import compute_fragment_energies as cfe
    cfe.JOBS = RECORDS
    bench = pd.read_csv(OUT / "sensitisation_benchmark_compounds.tsv", sep="\t")
    bench["cas"] = bench.cas.astype(str).str.split(";").str[0].str.strip()
    energies = pd.read_csv(OUT / "measured_set_energies.tsv", sep="\t")
    energies = energies.drop_duplicates("record_id").set_index("record_id")
    thiolate = record(species_key("C[S-]"))[0]["energy_hartree"]

    independent = bench[(bench.status == "ok") & (bench.in_calibration == "no")]
    profiles, rows = [], []

    def run(label, cas, basis, electrophile_key, adduct_key, depletion, stratum, dE, parent):
        got = scan(adduct_key, f"{label} ({basis})")
        if got is None:
            print(f"  no profile: {label} ({basis})", flush=True)
            return
        rs, es, r0 = got
        separated = record(electrophile_key)[0]["energy_hartree"] + thiolate
        rel = H * (es - separated)
        for r, e in zip(rs, rel):
            profiles.append(dict(compound=label, basis=basis, c_s_angstrom=round(float(r), 4),
                                 energy_vs_reactants_kcal=round(float(e), 4)))
        i = int(np.argmax(rel))
        row = dict(compound=label, cas=cas, basis=basis, parent_smiles=parent, stratum=stratum,
                   is_enal="yes" if cas in ENALS else "no",
                   cys_depletion_percent=depletion, dE_kcal=dE,
                   adduct_c_s_angstrom=round(r0, 4),
                   path_maximum_kcal=round(float(rel[i]), 3),
                   path_maximum_c_s_angstrom=round(float(rs[i]), 3),
                   maximum_is_interior="yes" if i < STEPS - 1 else "no",
                   energy_at_6_2_angstrom_kcal=round(float(rel[-1]), 3))
        for r in SAMPLE_R:
            row[f"approach_{str(r).replace('.', 'p')}_kcal"] = round(float(np.interp(r, rs, rel)), 3)
        rows.append(row)
        print(f"  {label} ({basis}): dE {dE:+.2f}, approach at 2.6 A "
              f"{row['approach_2p6_kcal']:+.2f}, max {row['path_maximum_kcal']:+.2f} "
              f"at {row['path_maximum_c_s_angstrom']:.2f} A", flush=True)

    print(f"fragment basis: {len(independent)} independent measured compounds", flush=True)
    for r in independent.itertuples():
        if r.cas not in energies.index:
            continue
        e = energies.loc[r.cas]
        run(getattr(r, "name"), r.cas, "radius-2 fragment", e.electrophile_job, e.adduct_job,
            float(r.cys_depl), r.stratum, float(r.dE_kcal), e.parent_smiles)

    print("parent basis: the four cinnamaldehydes, untruncated", flush=True)
    for cas in PARENTS:
        if cas not in energies.index:
            continue
        smiles = energies.loc[cas].parent_smiles
        adduct = parent_adduct(smiles)
        for smi in (smiles, adduct):
            if job(smi)["status"] != "ok":
                print(f"  parent species failed: {smi}", flush=True)
        row = bench[bench.cas == cas].iloc[0]
        run(row["name"], cas, "untruncated parent", species_key(smiles), species_key(adduct),
            float(row.cys_depl), row.stratum, float(row.dE_kcal), smiles)

    pd.DataFrame(profiles).to_csv(OUT / "barrier_probe_profile.tsv", sep="\t", index=False)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "barrier_probe.tsv", sep="\t", index=False)

    summary = []
    frag = frame[frame.basis == "radius-2 fragment"]
    quantities = [("reaction energy", "dE_kcal")] + \
                 [(f"approach energy at {r} A", f"approach_{str(r).replace('.', 'p')}_kcal")
                  for r in SAMPLE_R]
    for name, col in quantities:
        for label, sub in [("all independent compounds", frag),
                           ("enals", frag[frag.is_enal == "yes"])]:
            if len(sub) < 4:
                continue
            rho, p = stats.spearmanr(sub[col], sub.cys_depletion_percent)
            summary.append(dict(quantity=name, set=label, n=len(sub),
                                spearman_rho=round(float(rho), 3), p_value=round(float(p), 4)))
    pd.DataFrame(summary).to_csv(OUT / "barrier_probe_summary.tsv", sep="\t", index=False)
    print(f"written: barrier_probe_profile.tsv ({len(profiles)} points), "
          f"barrier_probe.tsv ({len(frame)} rows), barrier_probe_summary.tsv", flush=True)
    print(f"profiles with a maximum below {RMAX} A: "
          f"{(frame.maximum_is_interior == 'yes').sum()} of {len(frame)}", flush=True)


if __name__ == "__main__":
    main()
