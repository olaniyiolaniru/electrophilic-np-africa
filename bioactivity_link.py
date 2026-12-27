# -*- coding: utf-8 -*-
"""Test the released reactivity predictions against independently reported bioactivity.

The predicted quantity is a rate constant for reaction with glutathione. The reason that
quantity is interesting is that the potency of electrophiles as inducers of cytoprotective
enzymes, and their behaviour as protein-modifying agents generally, is known to scale with how
fast they react with thiols. That expectation has not been tested on this collection, and the
released set makes the test possible without any new measurement: a large share of the released
structures carry a PubChem identifier, and from there a standardised potency can be retrieved
from ChEMBL.

The procedure is deliberately simple and is fixed before any correlation is looked at:

    released structure -> PubChem CID (already in the provenance record)
                       -> ChEMBL identifier (UniChem, source 22 to source 1)
                       -> every activity ChEMBL reports with a pChEMBL value
                       -> median pChEMBL per compound

pChEMBL is ChEMBL's own standardised negative log molar potency, so values from different
assays are at least on one scale. The median over all reported activities is used rather than a
single assay, because natural products are tested against many targets and no single assay
covers the set. The question asked of the result is whether the predicted log rate constant
carries any information about that potency, within the electrophilic set, with molecular weight
and lipophilicity available as covariates because potency correlates with both.

Network access is required. Responses are cached in out/bioactivity_cache.json so that a rerun
costs nothing and the analysis is reproducible from the cache alone.

Inputs:   data/released_sites_annotated.tsv, data/anpdb_record_provenance.tsv,
          data/molecular_descriptors.tsv
Outputs:  out/bioactivity_link.tsv, out/bioactivity_summary.tsv

Run:  python bioactivity_link.py
Requires: pandas, numpy, scipy
"""
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "out"
OUT.mkdir(exist_ok=True)
CACHE = OUT / "bioactivity_cache.json"
UA = {"User-Agent": "electrophilic-np-africa/1.0 (reactivity-bioactivity link)"}
PAUSE = 0.25


def fetch(url, timeout=40):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.load(r)


FAILURES = []


def cached(cache, key, make):
    """Cache one lookup. A miss is cached; a failure is recorded separately and reported,
    because an endpoint that has moved otherwise looks exactly like a compound that nobody
    has ever assayed."""
    if key in cache:
        return cache[key]
    try:
        cache[key] = make()
    except urllib.error.HTTPError as e:
        if e.code == 404:
            cache[key] = None            # genuinely absent
        else:
            FAILURES.append((key, f"HTTP {e.code}"))
            return None
    except Exception as e:
        FAILURES.append((key, type(e).__name__))
        return None
    time.sleep(PAUSE)
    return cache[key]


def post(url, payload, timeout=40):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(),
                                 headers={**UA, "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.load(r)


def retrying(make, tries=4):
    """One lookup, retried with backoff. A single dropped connection partway through a long
    run would otherwise be recorded as an absence of data for every compound after it."""
    for attempt in range(tries):
        try:
            return make()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if attempt == tries - 1:
                raise
        except Exception:
            if attempt == tries - 1:
                raise
        time.sleep(2 ** attempt)
    return None


def resolve_identifiers(cache, keys, batch=100):
    """Fill the cache with InChIKey to ChEMBL identifier mappings, asking in batches.

    ChEMBL accepts a list filter, so a few thousand compounds cost tens of requests rather
    than thousands, which is both faster and far less likely to be interrupted."""
    todo = [k for k in keys if f"chembl-key:{k}" not in cache]
    print(f"resolving {len(todo)} identifiers in batches of {batch}")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]

        def go():
            return fetch("https://www.ebi.ac.uk/chembl/api/data/molecule.json?limit=1000"
                         "&molecule_structures__standard_inchi_key__in=" + ",".join(chunk))
        try:
            d = retrying(go) or {}
        except Exception as e:
            FAILURES.append((f"batch:{i}", type(e).__name__))
            continue
        found = {}
        for m in d.get("molecules", []):
            st = m.get("molecule_structures") or {}
            k = st.get("standard_inchi_key")
            if k:
                found[k] = m["molecule_chembl_id"]
        for k in chunk:
            cache[f"chembl-key:{k}"] = found.get(k)
        print(f"  {min(i + batch, len(todo)):>5}/{len(todo)}   {len(found)} matched in this batch")
        time.sleep(PAUSE)


def chembl_id(cache, inchikey):
    return cache.get(f"chembl-key:{inchikey}")


def potency(cache, chid):
    """Every activity ChEMBL reports for one molecule that carries a pChEMBL value."""
    def go():
        vals, url = [], (f"https://www.ebi.ac.uk/chembl/api/data/activity.json"
                         f"?molecule_chembl_id={chid}&pchembl_value__isnull=false&limit=200")
        while url:
            d = fetch(url)
            for a in d.get("activities", []):
                if a.get("pchembl_value"):
                    vals.append(dict(pchembl=float(a["pchembl_value"]),
                                     standard_type=a.get("standard_type"),
                                     assay_type=a.get("assay_type"),
                                     organism=a.get("target_organism")))
            nxt = d.get("page_meta", {}).get("next")
            url = ("https://www.ebi.ac.uk" + nxt) if nxt else None
        return vals
    return cached(cache, f"chembl:{chid}", lambda: retrying(go)) or []


def main():
    cache = json.loads(CACHE.read_text(encoding="utf-8")) if CACHE.exists() else {}
    rel = pd.read_csv(DATA / "released_sites_annotated.tsv", sep=chr(9))
    prov = pd.read_csv(DATA / "anpdb_record_provenance.tsv", sep=chr(9))
    desc = pd.read_csv(DATA / "molecular_descriptors.tsv", sep=chr(9))

    # Every structure carrying a site estimate is queried, not only the released ones: the
    # released set is small and a correlation needs compounds that have actually been assayed.
    # Which of them are inside the applicability domain is kept as a column so that the test
    # can be run on the released subset alone as well.
    est = pd.read_csv(DATA / "site_reactivity_estimates.tsv", sep=chr(9))
    released = set(rel.record_id)
    clean = set(rel.loc[rel.fidelity_clean == "yes", "record_id"])
    est = est.sort_values("dE_kcal")                       # most negative, i.e. fastest, first
    best = (est.drop_duplicates("record_id")
               .merge(prov[["molecule_id", "mol_name", "inchikey", "source_species", "family"]]
                      .rename(columns={"family": "source_family"}),
                      left_on="record_id", right_on="molecule_id", how="left"))
    best["compound"] = best.mol_name
    best["in_released_set"] = best.record_id.isin(released)
    best["fidelity_clean"] = np.where(best.record_id.isin(clean), "yes", "no")
    dcols = [c for c in ("molecule_id", "MW", "logP") if c in desc.columns]
    if len(dcols) == 3:
        best = best.merge(desc[dcols], on="molecule_id", how="left")
    have = best[best.inchikey.notna()].copy()
    print(f"{len(best)} structures carry a site estimate, {len(have)} of them an InChIKey; "
          f"{int(best.in_released_set.sum())} are in the released set\n")

    resolve_identifiers(cache, have.inchikey.dropna().unique().tolist())
    CACHE.write_text(json.dumps(cache), encoding="utf-8")
    n_mapped = sum(1 for k in have.inchikey.dropna().unique()
                   if cache.get(f"chembl-key:{k}"))
    print(f"{n_mapped} of {have.inchikey.nunique()} structures map to a ChEMBL entry; "
          f"retrieving their reported activities")

    rows = []
    for i, r in enumerate(have.itertuples(), 1):
        chid = chembl_id(cache, r.inchikey)
        acts = potency(cache, chid) if chid else []
        vals = [a["pchembl"] for a in acts]
        rows.append(dict(record_id=r.record_id, compound=r.compound,
                         source_species=r.source_species, source_family=r.source_family,
                         family=r.family, dE_kcal=r.dE_kcal,
                         in_released_set=r.in_released_set, fidelity_clean=r.fidelity_clean,
                         MW=getattr(r, "MW", np.nan), logP=getattr(r, "logP", np.nan),
                         chembl_id=chid, n_activities=len(vals),
                         median_pchembl=round(float(np.median(vals)), 3) if vals else np.nan,
                         max_pchembl=round(float(np.max(vals)), 3) if vals else np.nan))
        if i % 25 == 0:
            got = sum(1 for x in rows if x["n_activities"])
            print(f"  {i:4d}/{len(have)}   {got} with reported activity")
            CACHE.write_text(json.dumps(cache), encoding="utf-8")
    CACHE.write_text(json.dumps(cache), encoding="utf-8")

    if FAILURES:
        print(f"\n  {len(FAILURES)} lookups failed rather than returning an answer; "
              f"first few: {FAILURES[:3]}")
        print("  a systematic failure here is indistinguishable from an absence of activity "
              "data, so the run should be repeated before the result is believed.")

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "bioactivity_link.tsv", sep=chr(9), index=False)
    ok = out.dropna(subset=["median_pchembl"])
    print(f"\n{len(out)} structures queried; {int(out.chembl_id.notna().sum())} found in ChEMBL; "
          f"{len(ok)} carry at least one standardised potency\n")

    # A more negative addition energy means a faster predicted reaction, so if reactivity
    # drove potency the correlation with pChEMBL would be negative.
    res = []
    strata = [("all with a site estimate", ok),
              ("enone sites", ok[ok.family == "enone"]),
              ("ester sites", ok[ok.family == "ester"]),
              ("inside the applicability domain", ok[ok.in_released_set]),
              ("fidelity-clean", ok[ok.fidelity_clean == "yes"])]
    for label, sub in strata:
        if len(sub) < 10:
            res.append(dict(stratum=label, n=len(sub), note="too few compounds to report"))
            continue
        rho, p = spearmanr(sub.dE_kcal, sub.median_pchembl)
        row = dict(stratum=label, n=len(sub),
                   spearman_rho_dE_vs_potency=round(float(rho), 3), p_value=round(float(p), 5),
                   median_pchembl=round(float(sub.median_pchembl.median()), 2),
                   activities_total=int(sub.n_activities.sum()), note="")
        if sub.logP.notna().sum() > 10:
            row["rho_logP_vs_potency"] = round(
                float(spearmanr(sub.logP.fillna(sub.logP.median()), sub.median_pchembl)[0]), 3)
        res.append(row)
    summary = pd.DataFrame(res)
    summary.to_csv(OUT / "bioactivity_summary.tsv", sep=chr(9), index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
