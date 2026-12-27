"""State what the released set resolves, family by family, and turn that resolution into the
measurement panel it implies.

Two sites that share a radius-2 environment share the computed energy and therefore the
released estimate. That is what makes a precomputed library cheap, and it is also what fixes
how finely the release can rank. This script reports both consequences on the same basis for
both released families, names the largest group of structures that share one estimate, and
reduces the fidelity-clean tier to the set of measurements that would actually distinguish its
members.

Three outputs:

  release_resolution.tsv        per family: sites, structures, distinct estimates, the size of
                                the largest group sharing one estimate, and the span of the
                                estimates against the median width of their intervals
  release_degeneracy_groups.tsv every group of five or more structures sharing one environment,
                                with the environment, its heavy-atom count and its members
  shortlist_measurement_panel.tsv  one representative per distinct environment in the enone
                                fidelity-clean tier, chosen as the lightest parent in the group,
                                with the number of released structures it stands for and whether
                                its environment is one the calibration already holds

Two structures sharing an environment share the estimate, so measuring both is a replicate and
not a second datum. The experimental unit is therefore the environment, and the panel is the
set of environments. Its size against the number of fragment groups the calibration already
holds is what measuring the panel would add.

Run:  python release_resolution.py
Inputs (data/): released_sites_annotated.tsv, calibration_complete.tsv
Outputs (out/): release_resolution.tsv, release_degeneracy_groups.tsv,
                shortlist_measurement_panel.tsv
Requires: numpy, pandas, rdkit
"""
from pathlib import Path
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.warning")
DATA = Path("data"); OUT = Path("out"); OUT.mkdir(exist_ok=True)
MIN_GROUP = 5


def heavy_atoms(smiles):
    m = Chem.MolFromSmiles(smiles)
    return int(m.GetNumHeavyAtoms()) if m is not None else None


def mass(smiles):
    m = Chem.MolFromSmiles(smiles)
    return float(Descriptors.MolWt(m)) if m is not None else np.nan


def main():
    d = pd.read_csv(DATA / "released_sites_annotated.tsv", sep="\t")
    d["interval_width"] = d.prediction_interval_high - d.prediction_interval_low
    rows, groups = [], []

    for family, g in list(d.groupby("family")) + [("both families", d)]:
        est = g.pred_log10_kGSH.round(6)
        counts = g.groupby("fragment_smiles").record_id.nunique()
        largest_env = counts.idxmax()
        rows.append(dict(
            family=family, sites=len(g), structures=g.record_id.nunique(),
            share_of_release_percent=round(100 * len(g) / len(d), 1),
            distinct_environments=g.fragment_smiles.nunique(),
            distinct_estimates=int(est.nunique()),
            sites_per_distinct_estimate=round(len(g) / est.nunique(), 2),
            largest_group_structures=int(counts.max()),
            largest_group_environment=largest_env,
            largest_group_heavy_atoms=heavy_atoms(largest_env),
            second_largest_group_structures=int(counts.sort_values().iloc[-2]),
            estimate_span_log_units=round(float(est.max() - est.min()), 2),
            median_interval_width_log_units=round(float(g.interval_width.median()), 2),
            span_in_interval_widths=round(float((est.max() - est.min())
                                                / g.interval_width.median()), 2)))

    for family in ("enone", "ester"):
        tier = d[(d.fidelity_clean == "yes") & (d.family == family)]
        est = tier.pred_log10_kGSH.round(6)
        counts = tier.groupby("fragment_smiles").record_id.nunique()
        rows.append(dict(
            family=f"{family} fidelity-clean tier", sites=len(tier),
            structures=tier.record_id.nunique(),
            share_of_release_percent=round(100 * len(tier) / len(d), 1),
            distinct_environments=tier.fragment_smiles.nunique(),
            distinct_estimates=int(est.nunique()),
            sites_per_distinct_estimate=round(len(tier) / est.nunique(), 2),
            largest_group_structures=int(counts.max()),
            largest_group_environment=counts.idxmax(),
            largest_group_heavy_atoms=heavy_atoms(counts.idxmax()),
            second_largest_group_structures=int(counts.sort_values().iloc[-2]),
            estimate_span_log_units=round(float(est.max() - est.min()), 2),
            median_interval_width_log_units=round(float(tier.interval_width.median()), 2),
            span_in_interval_widths=round(float((est.max() - est.min())
                                                / tier.interval_width.median()), 2)))
    pd.DataFrame(rows).to_csv(OUT / "release_resolution.tsv", sep="\t", index=False)
    clean = d[(d.fidelity_clean == "yes") & (d.family == "enone")]

    for env, g in d.groupby("fragment_smiles"):
        if g.record_id.nunique() < MIN_GROUP:
            continue
        names = g.drop_duplicates("record_id")
        groups.append(dict(
            environment=env, heavy_atoms=heavy_atoms(env), family=g.family.iloc[0],
            structures=int(names.record_id.nunique()), sites=len(g),
            predicted_log10_kGSH=round(float(g.pred_log10_kGSH.iloc[0]), 3),
            interval_low=round(float(g.prediction_interval_low.iloc[0]), 3),
            interval_high=round(float(g.prediction_interval_high.iloc[0]), 3),
            fidelity_clean_structures=int((names.fidelity_clean == "yes").sum()),
            parent_mass_min=round(float(names.parent_smiles.map(mass).min()), 1),
            parent_mass_max=round(float(names.parent_smiles.map(mass).max()), 1),
            source_families=", ".join(sorted(set(names.source_family.dropna()))[:6]),
            members="; ".join(sorted(names.compound.astype(str)))))
    groups = pd.DataFrame(groups).sort_values("structures", ascending=False)
    groups.to_csv(OUT / "release_degeneracy_groups.tsv", sep="\t", index=False)

    width = float(clean.interval_width.median())
    calibration = pd.read_csv(DATA / "calibration_complete.tsv", sep="\t")
    held = set(calibration[calibration.family == "enone"].fragment_smiles)
    panel = []
    for env, g in clean.groupby("fragment_smiles"):
        g = g.drop_duplicates("record_id").copy()
        g["parent_mass"] = g.parent_smiles.map(mass)
        rep = g.sort_values(["parent_mass", "compound"]).iloc[0]
        panel.append(dict(
            representative=rep.compound, source_species=rep.source_species,
            source_family=rep.source_family, family=rep.family,
            parent_mass=round(float(rep.parent_mass), 1),
            environment=env, environment_heavy_atoms=heavy_atoms(env),
            dE_kcal=round(float(rep.dE_kcal), 3),
            predicted_log10_kGSH=round(float(rep.pred_log10_kGSH), 3),
            interval_low=round(float(rep.prediction_interval_low), 3),
            interval_high=round(float(rep.prediction_interval_high), 3),
            structures_represented=int(g.record_id.nunique()),
            other_structures=int(g.record_id.nunique() - 1),
            environment_in_calibration="yes" if env in held else "no"))
    panel = pd.DataFrame(panel).sort_values("predicted_log10_kGSH",
                                            ascending=False).reset_index(drop=True)
    panel.to_csv(OUT / "shortlist_measurement_panel.tsv", sep="\t", index=False)

    lo, hi = panel.predicted_log10_kGSH.min(), panel.predicted_log10_kGSH.max()
    bands = int(np.ceil((hi - lo) / width)) or 1
    occupied = len(set(np.floor((panel.predicted_log10_kGSH - lo) / width).astype(int)))
    new_groups = int((panel.environment_in_calibration == "no").sum())
    print(pd.DataFrame(rows)[["family", "sites", "structures", "distinct_estimates",
                              "largest_group_structures", "estimate_span_log_units",
                              "span_in_interval_widths"]].to_string(index=False))
    print(f"\ndegeneracy groups of {MIN_GROUP} or more structures: {len(groups)}, "
          f"covering {int(groups.structures.sum()):,} of {d.record_id.nunique():,} structures")
    print(f"measurement panel: {len(panel)} environments standing for "
          f"{clean.record_id.nunique()} fidelity-clean structures over {len(clean)} sites")
    print(f"  predicted range {lo:.2f} to {hi:.2f} log units, median interval width {width:.2f}, "
          f"so {occupied} of {bands} resolvable bands are occupied")
    print(f"  {new_groups} of {len(panel)} environments are absent from the "
          f"{len(held)} the enone calibration holds, so measuring the panel would take its "
          f"distinct descriptor values from {len(held)} to {len(held) + new_groups}")
    print("written: release_resolution.tsv, release_degeneracy_groups.tsv, "
          "shortlist_measurement_panel.tsv")


if __name__ == "__main__":
    main()
