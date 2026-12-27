# -*- coding: utf-8 -*-
"""Extend the motif screen and the site enumeration to the whole COCONUT collection.

The reactivity model is deployed here on one regional collection. Whether it could be deployed
on natural-product space generally is a question about the local fragments rather than about
the compounds: the descriptor is a property of the radius-2 neighbourhood, so two compounds
that share that neighbourhood share the computed energy, and the cost of widening is set by how
many distinct neighbourhoods exist rather than by how many compounds do.

This script answers that empirically. It applies the same 22-pattern motif library and the same
site enumeration to every COCONUT record, builds the radius-2 fragment for each
conjugated-carbonyl core without computing anything, and reports three things: the motif
landscape at that scale, the rate at which new distinct fragments accumulate as records are
added, and the share of the enumerated sites whose fragment already has a computed energy in
the deposited library. No quantum calculation is performed.

Inputs:   the COCONUT export (path given on the command line or COCONUT_CSV),
          data/motif_library.tsv, data/all_natural_products_energies.tsv
Outputs:  out/coconut_motif_prevalence.tsv, out/coconut_fragment_accumulation.tsv,
          out/coconut_coverage.tsv, out/coconut_new_fragments.tsv

Run:  python coconut_extension.py [path/to/coconut.csv]
Requires: numpy, pandas, rdkit
"""
import hashlib
import os
import sys
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "out"
OUT.mkdir(exist_ok=True)
CORE = Chem.MolFromSmarts("[CX3]=[CX3][CX3]=[OX1]")
FLAVONOL = Chem.MolFromSmarts("[OX2;R]C=C([OX2H1])C(=O)")
CHUNK = 2000
# The vocabulary count is a function of the truncation radius and of the collection, so both
# are parameters: a result quoted for one radius on one set says nothing about either choice.
RADIUS = int(os.environ.get("FRAGMENT_RADIUS", "2"))
LABEL = os.environ.get("SET_LABEL", "coconut")
SMILES_COLUMN = os.environ.get("SMILES_COLUMN", "canonical_smiles")


def load_library():
    lib = pd.read_csv(DATA / "motif_library.tsv", sep=chr(9))
    pats = []
    for r in lib.itertuples():
        p = Chem.MolFromSmarts(r.smarts)
        if p is not None:
            pats.append((r.motif_id, p))
    return pats


PATTERNS = load_library()


def fragment(m, hit, radius=2):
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


def one_batch(smiles):
    """Motif hits and conjugated-carbonyl fragments for one batch of records."""
    motifs, frags, parsed, bearing = [], [], 0, 0
    for smi in smiles:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        parsed += 1
        hits = [mid for mid, p in PATTERNS if m.HasSubstructMatch(p)]
        if hits:
            bearing += 1
            motifs.extend(hits)
        if m.HasSubstructMatch(FLAVONOL):
            continue
        for core in m.GetSubstructMatches(CORE):
            try:
                frags.append(fragment(m, list(core), RADIUS))
            except Exception:
                pass
    return motifs, frags, parsed, bearing


def read_smiles(path):
    """SMILES from a comma- or tab-separated export, plain, zipped or gzipped."""
    path = Path(path)
    sep = chr(9) if any(s in path.name for s in (".txt", ".tsv")) else ","
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as z:
            with z.open(z.namelist()[0]) as f:
                df = pd.read_csv(f, usecols=[SMILES_COLUMN], sep=sep)
    else:
        df = pd.read_csv(path, usecols=[SMILES_COLUMN], sep=sep,
                         compression="gzip" if path.suffix == ".gz" else "infer")
    return df[SMILES_COLUMN].dropna().astype(str).tolist()


def main():
    src = (sys.argv[1] if len(sys.argv) > 1
           else os.environ.get("COCONUT_CSV", str(DATA / "coconut.csv")))
    smiles = read_smiles(src)
    print(f"{LABEL}: {len(smiles):,} records read at fragment radius {RADIUS}")

    batches = [smiles[i:i + CHUNK] for i in range(0, len(smiles), CHUNK)]
    motifs, frags, parsed, bearing = [], [], 0, 0
    with ProcessPoolExecutor(max_workers=max(1, (os.cpu_count() or 4) - 1)) as ex:
        for i, (mo, fr, pa, be) in enumerate(ex.map(one_batch, batches), 1):
            motifs.extend(mo); frags.extend(fr); parsed += pa; bearing += be
            if i % 25 == 0 or i == len(batches):
                print(f"  {i*CHUNK:>7,} records   {bearing:>7,} motif-bearing   "
                      f"{len(frags):>7,} conjugated-carbonyl sites")

    prev = (pd.Series(motifs).value_counts().rename_axis("motif_id")
            .reset_index(name="n_compound_hits"))
    prev["share_of_parsed_percent"] = (100 * prev.n_compound_hits / parsed).round(3)
    prev.to_csv(OUT / f"{LABEL}_r{RADIUS}_motif_prevalence.tsv", sep=chr(9), index=False)

    # how fast does the vocabulary of distinct local environments grow
    rng = np.random.default_rng(42)
    arr = np.array(frags, dtype=object)[rng.permutation(len(frags))]
    seen, curve, step = set(), [], max(1, len(arr) // 60)
    for i, f in enumerate(arr, 1):
        seen.add(f)
        if i % step == 0 or i == len(arr):
            curve.append(dict(sites=i, distinct_fragments=len(seen),
                              new_per_site=round(len(seen) / i, 4)))
    pd.DataFrame(curve).to_csv(OUT / f"{LABEL}_r{RADIUS}_fragment_accumulation.tsv", sep=chr(9), index=False)

    # how much of it the deposited library already covers
    have = pd.read_csv(DATA / "all_natural_products_energies.tsv", sep=chr(9))
    have = set(have[have.status == "ok"].fragment_smiles.dropna())
    counts = pd.Series(frags).value_counts()
    covered_frag = int(sum(1 for f in counts.index if f in have))
    covered_site = int(counts[[f in have for f in counts.index]].sum())
    cov = pd.DataFrame([dict(
        records_parsed=parsed, motif_bearing=bearing,
        motif_bearing_percent=round(100 * bearing / parsed, 2),
        conjugated_carbonyl_sites=len(frags),
        distinct_fragments=int(counts.size),
        sites_per_distinct_fragment=round(len(frags) / max(counts.size, 1), 2),
        fragments_already_computed=covered_frag,
        sites_already_covered=covered_site,
        sites_already_covered_percent=round(100 * covered_site / max(len(frags), 1), 2),
        fragments_still_to_compute=int(counts.size) - covered_frag)])
    cov.to_csv(OUT / f"{LABEL}_r{RADIUS}_coverage.tsv", sep=chr(9), index=False)

    # the complete frequency table, every environment the collection occupies, so that a
    # vocabulary comparison can be made on full vocabularies rather than on the uncomputed
    # remainder alone
    allf = counts.rename_axis("fragment_smiles").reset_index(name="n_sites")
    allf["already_computed"] = ["yes" if f in have else "no" for f in allf.fragment_smiles]
    allf.to_csv(OUT / f"{LABEL}_r{RADIUS}_all_fragments.tsv", sep=chr(9), index=False)

    new = counts[[f not in have for f in counts.index]].rename_axis("fragment_smiles")
    new = new.reset_index(name="n_sites")
    new["cumulative_site_share_percent"] = (100 * new.n_sites.cumsum() / len(frags)).round(3)
    new.to_csv(OUT / f"{LABEL}_r{RADIUS}_new_fragments.tsv", sep=chr(9), index=False)

    print()
    print(cov.T.to_string(header=False))
    print()
    for k in (500, 1000, 2000, 5000, 10000):
        if k <= len(new):
            print(f"  computing the {k:>6,} most frequent new fragments would raise site "
                  f"coverage to {covered_site/len(frags)*100 + new.cumulative_site_share_percent.iloc[k-1]:.1f}%")


if __name__ == "__main__":
    main()
