"""Reproduce the offline tabular analysis with one command, then check the result against the
deposited tables.

Each stage writes its outputs to out/ under the same file name the corresponding table carries
in data/, so the check is a field-by-field comparison of a fresh run against the deposit: same
columns in the same order, identical text, and numerical agreement to within floating-point
tolerance.

What this driver does not cover, and why:

  * Energy recomputation from structures. It needs xTB and is driven by
    compute_fragment_energies.py. The deposited energies are the input here, not an output.
  * Every table derived from the two whole collections: the motif prevalences, coverage,
    fragment accumulation, vocabulary overlap and concentration, the radius sweep, the
    size-normalised density and the motif-enrichment intervals. These need the COCONUT release
    and the ChEMBL release, which are too large to deposit. They are rebuilt by
    coconut_extension.py, vocabulary_comparison.py, vocabulary_depth_control.py,
    size_normalised_density.py and motif_enrichment_intervals.py from those releases, each
    identified by name, by SHA-256 and by a record-identifier manifest in
    out/comparison_arm_provenance.tsv.
  * The transfer benchmark of sensitisation_benchmark.py, which needs the published measured
    set and the energies computed for it.

  * The approach-coordinate scans of barrier_probe.py and the alternative-method recomputation
    of method_sensitivity.py, both of which need xTB.

The closing report names the tables compared rather than claiming the whole analysis, and
out/reproduction_coverage.tsv records the stages run and the tables checked, so the counts
quoted elsewhere can be read from a deposited table.

Run:  python reproduce_all.py
Requires: numpy, pandas, scipy, rdkit
"""
import subprocess, sys, time
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "out"
TOL = 1e-6          # generous: observed agreement is at the 1e-13 level

STAGES = [
    ("annotate_motifs.py", "motif inventory, source-family prevalence, property contrasts, rule checks"),
    ("model_and_selection.py", "family calibrations, cross-validation, site estimates, selection pool"),
    ("benchmark_descriptor.py", "descriptor baselines, nested test, resolution counts"),
    ("y_randomisation.py", "chance-correlation check by response permutation"),
    ("compare_chemical_space.py", "property-matched comparison with the frozen reference"),
    ("reactivity_checks.py", "held-out ester test and thiol-surrogate sensitivity"),
    ("validation_metrics.py", "cross-validation optimism, external metrics, held-out error by leverage"),
    ("validate_annotations.py", "annotation sample against independent structure records"),
    ("normalise_taxonomy.py", "family and species counts after synonym normalisation"),
    ("standardise_compound_names.py", "accepted compound names beside the source spellings"),
    ("source_provenance_flags.py", "released records whose recorded source is not credible"),
    ("release_resolution.py", "what the released set resolves, and the measurement panel it implies"),
    ("core_null_model.py", "shared core and collection-specific tails against null models"),
    ("vocabulary_size_null.py", "overlap against a null holding each arm's vocabulary size fixed"),
    ("external_descriptor_comparison.py", "count baseline and family resolution outside the calibration"),
    ("dft_reference_check.py", "addition energies against a hybrid density-functional reference"),
]


def run(script):
    t0 = time.time()
    r = subprocess.run([sys.executable, str(HERE / script)], cwd=HERE,
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    return r.returncode, time.time() - t0, (r.stdout or "") + (r.stderr or "")


def compare(name):
    """Compare one regenerated table with its deposited counterpart."""
    a = pd.read_csv(OUT / name, sep="\t")
    b = pd.read_csv(DATA / name, sep="\t")
    if a.shape != b.shape:
        return False, f"shape {a.shape} against {b.shape}"
    if a.columns.tolist() != b.columns.tolist():
        return False, "column order differs"
    worst = 0.0
    for c in a.columns:
        if a[c].dtype.kind == "f" and b[c].dtype.kind == "f":
            d = (a[c] - b[c]).abs().max()
            worst = max(worst, 0.0 if pd.isna(d) else float(d))
        elif not a[c].fillna("").astype(str).equals(b[c].fillna("").astype(str)):
            return False, f"text differs in {c}"
    return worst <= TOL, f"largest numerical difference {worst:.1e}"


def main():
    print("Reproducing the deposited analyses\n" + "=" * 72)
    failed = []
    for script, what in STAGES:
        code, secs, log = run(script)
        print(f"  {'ok  ' if code == 0 else 'FAIL'}  {script:28s} {secs:6.1f} s   {what}")
        if code != 0:
            failed.append(script)
            print("\n".join("        " + l for l in log.strip().splitlines()[-12:]))
    print()
    if failed:
        print("Stages that did not complete:", ", ".join(failed))
        return 1

    print("Comparing every regenerated table with the deposit\n" + "=" * 72)
    rows, mismatched = [], []
    for p in sorted(OUT.glob("*.tsv")):
        if not (DATA / p.name).is_file():
            continue
        ok, note = compare(p.name)
        rows.append((p.name, ok, note))
        if not ok:
            mismatched.append(p.name)
    for name, ok, note in rows:
        print(f"  {'match' if ok else 'DIFFERS':8s}  {name:38s} {note}")
    print()
    print(f"{sum(1 for _n, ok, _x in rows if ok)} of {len(rows)} deposited tables reproduced")
    if mismatched:
        print("Tables that differ:", ", ".join(mismatched))
        return 1
    coverage = [dict(item="stage", name=script, description=what)
                for script, what in STAGES]
    coverage += [dict(item="table compared", name=name, description=note)
                 for name, _ok, note in rows]
    coverage.append(dict(item="total", name=f"{len(STAGES)} stages, {len(rows)} tables",
                         description="stages re-executed and deposited tables compared "
                                     "field by field by this driver"))
    pd.DataFrame(coverage).to_csv(OUT / "reproduction_coverage.tsv", sep="\t", index=False)
    print(f"The {len(rows)} tables listed above were reproduced from the deposited inputs by "
          f"the {len(STAGES)} stages of this driver, as recorded in out/reproduction_coverage.tsv.")
    print("Not covered here, for the reasons in this script's header: the quantum energies, "
          "the tables derived from the COCONUT and ChEMBL releases, and the transfer "
          "benchmark. Those are rebuilt by their own scripts from the arms named in "
          "out/comparison_arm_provenance.tsv.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
