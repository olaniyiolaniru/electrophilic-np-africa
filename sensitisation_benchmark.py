# -*- coding: utf-8 -*-
"""Test the transfer prediction against measured cysteine-peptide depletion.

The vocabulary comparison finds that natural-product and synthetic reactive chemistry share a
small core of local environments and otherwise occupy disjoint tails, and concludes that a
descriptor calibrated on one chemistry should transfer across the core and not across the
tails. That is a prediction with a stated failure mode, and this script tests it.

The comparison is fixed here before any result is examined:

  response    percent cysteine-peptide depletion, as measured under one protocol in the
              Cosmetics Europe skin-sensitisation database
  predictor   the computed thiolate-addition energy of the radius-2 environment of the
              compound's fastest conjugated-carbonyl site
  strata      whether that environment lies in the shared core, meaning it occurs in both
              the natural-product and the synthetic collection, or in a tail
  statistic   Spearman rank correlation, computed within each stratum
  exclusions  any compound whose environment is also a calibration environment, since the
              descriptor was fitted on those and the comparison would be circular

A more negative addition energy denotes a faster predicted reaction, so the predicted
relationship with depletion is negative.

Inputs:   a CSV of the measured set with columns name, cas, smiles, cys_depl
          data/all_natural_products_energies.tsv       computed environments
          data/calibration_energies.tsv                the calibration environments
          out/coconut_r2_all_fragments.tsv             natural-product vocabulary
          out/chembl_r2_all_fragments.tsv              synthetic vocabulary
Outputs:  out/sensitisation_benchmark_compounds.tsv, out/sensitisation_benchmark_summary.tsv

Run:  python sensitisation_benchmark.py measured_set.csv
Requires: numpy, pandas, scipy, rdkit
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from scipy.stats import spearmanr

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "out"
OUT.mkdir(exist_ok=True)

CORE = Chem.MolFromSmarts("[CX3]=[CX3][CX3]=[OX1]")
FLAVONOL = Chem.MolFromSmarts("[OX2;R]C=C([OX2H1])C(=O)")
RADIUS = 2


def fragment(m, hit, radius=RADIUS):
    """The radius-2 environment of one site, built exactly as the screen builds it."""
    keep = set(hit); front = set(hit)
    for _ in range(radius):
        front = {a.GetIdx() for i in front for a in m.GetAtomWithIdx(i).GetNeighbors()}
        keep |= front
    changed = True
    while changed:
        changed = False
        for ring in m.GetRingInfo().AtomRings():
            if (keep.intersection(ring)
                    and all(m.GetAtomWithIdx(i).GetIsAromatic() for i in ring)
                    and not set(ring) <= keep):
                keep.update(ring); changed = True
    rw = Chem.RWMol(m)
    for i in range(m.GetNumAtoms()):
        a = rw.GetAtomWithIdx(i)
        if i in keep and any(n.GetIdx() not in keep for n in a.GetNeighbors()):
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            a.SetNumExplicitHs(0); a.SetNoImplicit(False)
    for i in sorted(set(range(m.GetNumAtoms())) - keep, reverse=True):
        rw.RemoveAtom(i)
    f = rw.GetMol(); Chem.SanitizeMol(f)
    return Chem.MolToSmiles(Chem.MolFromSmiles(Chem.MolToSmiles(f)))


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    meas = pd.read_csv(sys.argv[1])
    meas = meas[meas.smiles.notna() & meas.cys_depl.notna()].copy()
    smiles_of = dict(zip(meas.cas.astype(str), meas.smiles.astype(str)))

    # energies come from the screen library and, for environments the screen never met,
    # from a run over the measured set under the identical protocol
    frames = []
    for f in (DATA / "all_natural_products_energies.tsv",
              OUT / "measured_set_energies.tsv"):
        if f.is_file():
            frames.append(pd.read_csv(f, sep="\t"))
    en = pd.concat(frames, ignore_index=True)
    en = en[en.status == "ok"].dropna(subset=["fragment_smiles", "dE_kcal"])
    energy = en.groupby("fragment_smiles").dE_kcal.mean().to_dict()
    print(f"energy library: {len(energy):,} distinct environments")

    cal = pd.read_csv(DATA / "calibration_energies.tsv", sep="\t")
    cal_env = set(cal.fragment_smiles.dropna())

    npv = set(pd.read_csv(OUT / "coconut_r2_all_fragments.tsv", sep="\t").fragment_smiles)
    syv = set(pd.read_csv(OUT / "chembl_r2_all_fragments.tsv", sep="\t").fragment_smiles)
    shared = npv & syv

    rows = []
    for r in meas.itertuples():
        m = Chem.MolFromSmiles(str(r.smiles))
        if m is None:
            rows.append(dict(name=r.name, cas=r.cas, cys_depl=r.cys_depl,
                             status="unparsable")); continue
        if m.HasSubstructMatch(FLAVONOL):
            rows.append(dict(name=r.name, cas=r.cas, cys_depl=r.cys_depl,
                             status="flavonol excluded")); continue
        hits = m.GetSubstructMatches(CORE)
        if not hits:
            rows.append(dict(name=r.name, cas=r.cas, cys_depl=r.cys_depl,
                             status="no conjugated-carbonyl site")); continue
        best = None
        for h in hits:
            try:
                frag = fragment(m, list(h))
            except Exception:
                continue
            dE = energy.get(frag)
            if dE is not None and (best is None or dE < best[1]):
                best = (frag, dE)
        if best is None:
            rows.append(dict(name=r.name, cas=r.cas, cys_depl=r.cys_depl, n_sites=len(hits),
                             status="site enumerated, environment not computed")); continue
        frag, dE = best
        rows.append(dict(name=r.name, cas=r.cas, cys_depl=r.cys_depl, n_sites=len(hits),
                         environment=frag, dE_kcal=round(float(dE), 3),
                         stratum="shared core" if frag in shared else "tail",
                         in_calibration="yes" if frag in cal_env else "no",
                         status="ok"))
    comp = pd.DataFrame(rows)
    comp.to_csv(OUT / "sensitisation_benchmark_compounds.tsv", sep="\t", index=False)

    print(f"measured set                        {len(meas)}")
    for st, n in comp.status.value_counts().items():
        print(f"  {st:<42} {n}")

    ok = comp[comp.status == "ok"]
    ind = ok[ok.in_calibration == "no"]
    print(f"\nwith a computed environment         {len(ok)}")
    print(f"independent of the calibration      {len(ind)}  "
          f"({ok.in_calibration.eq('yes').sum()} excluded as circular)")
    print(f"distinct environments among those   {ind.environment.nunique()}  "
          f"<- the comparison is at class level, not within class")

    res = []
    for label, sub in (("all independent compounds", ind),
                       ("shared core", ind[ind.stratum == "shared core"]),
                       ("tail", ind[ind.stratum == "tail"])):
        if len(sub) < 4:
            res.append(dict(stratum=label, n=len(sub), note="too few to report")); continue
        rho, p = spearmanr(sub.dE_kcal, sub.cys_depl)
        res.append(dict(stratum=label, n=len(sub),
                        distinct_environments=int(sub.environment.nunique()),
                        families=",".join(sorted(set(sub.family.dropna())))
                        if "family" in sub.columns else "",
                        spearman_rho=round(float(rho), 3), p_value=round(float(p), 4),
                        median_depletion=round(float(sub.cys_depl.median()), 1),
                        note=""))
    summ = pd.DataFrame(res)
    summ.to_csv(OUT / "sensitisation_benchmark_summary.tsv", sep="\t", index=False)

    # ---- how much of the stratum ordering rests on any single compound
    def rho_of(d):
        return spearmanr(d.dE_kcal, d.cys_depl)[0] if len(d) >= 3 else float("nan")

    core0, tail0 = (rho_of(ind[ind.stratum == "shared core"]),
                    rho_of(ind[ind.stratum == "tail"]))
    sens = []
    for idx in ind.index:
        d = ind.drop(idx)
        c, t = rho_of(d[d.stratum == "shared core"]), rho_of(d[d.stratum == "tail"])
        holds = abs(c) > abs(t) if (c == c and t == t) else False
        sens.append(dict(compound_removed=ind.loc[idx, "name"],
                         core_rho=round(float(c), 3) if c == c else None,
                         tail_rho=round(float(t), 3) if t == t else None,
                         ordering_holds="yes" if holds else "no",
                         tail_sign_flips="yes" if (t == t and t > 0) else "no"))
    sdf = pd.DataFrame(sens)
    sdf.to_csv(OUT / "sensitisation_benchmark_sensitivity.tsv", sep="\t", index=False)
    n_break = int((sdf.ordering_holds == "no").sum())
    n_flip = int((sdf.tail_sign_flips == "yes").sum())
    print(f"\nleave-one-out over the {len(ind)} independent compounds:")
    print(f"  the ordering |core| > |tail| holds for the full set ({core0:.3f} against "
          f"{tail0:.3f})")
    print(f"  it is destroyed by {n_break} of {len(ind)} single-compound deletions, and "
          f"{n_flip} of those flip the tail coefficient's sign")
    for r in sdf[sdf.ordering_holds == "no"].itertuples():
        print(f"     without {r.compound_removed:<32} core {r.core_rho}  tail {r.tail_rho}")

    # ---- does the method itself declare these sites in reach
    acid = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
    checks = []
    for r in ok.itertuples():
        f = Chem.MolFromSmiles(r.environment)
        par = Chem.MolFromSmiles(str(smiles_of.get(r.cas, "")) or "C")
        gained = (len(f.GetSubstructMatches(acid))
                  - (len(par.GetSubstructMatches(acid)) if par else 0)) if f else 0
        checks.append(dict(name=r.name, environment=r.environment,
                           gains_carboxylic_acid="yes" if gained > 0 else "no",
                           in_calibration=r.in_calibration, stratum=r.stratum))
    cdf = pd.DataFrame(checks)
    cdf.to_csv(OUT / "sensitisation_benchmark_applicability.tsv", sep="\t", index=False)
    g = cdf[cdf.gains_carboxylic_acid == "yes"]
    print(f"\napplicability screen on the benchmark compounds:")
    print(f"  {len(g)} of {len(cdf)} environments gain a carboxylic acid the parent does not "
          f"carry, which the structural alerts would exclude from a released set")
    for r in g.itertuples():
        print(f"     {r.name:<24} {r.environment}")
    print()
    print(summ.to_string(index=False))
    print("\nA negative coefficient is the direction a faster predicted reaction requires.")


if __name__ == "__main__":
    main()
