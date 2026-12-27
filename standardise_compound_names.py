# -*- coding: utf-8 -*-
"""Carry the accepted compound name alongside the name the source database records.

The source collection records some compounds under a spelling that differs from the accepted
one, so a reader who looks up a name from the article in the released tables does not find it.
The names were already standardised for the article and the standardisation is recorded in the
case-study table, but the released tables carried only the source spelling. This script adds a
compound_name_standardised column to each released table, leaving the source column untouched
so that nothing is lost, and writes the mapping it applied.

Only spellings confirmed against an external record are mapped. Everything else is passed
through unchanged, so a name absent from the map is reported as such rather than guessed at.

Every field is read as text and written back unchanged, so the only difference from the input
table is the column added here, line endings included. Reading a column of integers that carries blanks as numbers and
writing it back would reformat it.

Inputs:   data/released_sites_annotated.tsv, data/selection_pool.tsv,
          data/site_reactivity_estimates.tsv, data/case_study_enones.tsv,
          data/anpdb_annotations.tsv, data/anpdb_record_provenance.tsv
Outputs:  out/compound_name_standardisation.tsv, and a standardised column added in place to
          each table above

Run:  python standardise_compound_names.py
Requires: pandas
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "out"
OUT.mkdir(exist_ok=True)

# source spelling to accepted spelling. The evidence is the PubChem identifier the
# provenance table already carries for that record, so the mapping rests on the deposit
# rather than on an outside lookup.
MAP = {
    "ar-tumerone": ("ar-turmerone", "PubChem CID 558221"),
    "alpha-tumerone": ("alpha-turmerone", "PubChem CID 14632996"),
}

# table to the column holding the source compound name
TABLES = {
    "released_sites_annotated.tsv": "compound",
    "selection_pool.tsv": "compound",
    "site_reactivity_estimates.tsv": "compound",
    "case_study_enones.tsv": "anpdb_name",
    "anpdb_annotations.tsv": "mol_name",
    "anpdb_record_provenance.tsv": "mol_name",
}
NEW = "compound_name_standardised"


def main():
    rows, touched = [], 0
    for name, col in TABLES.items():
        copies = [f for f in (DATA / name, OUT / name) if f.is_file()]
        if not copies:
            print(f"absent, skipped: {name}")
            continue
        for f in copies:
            d = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False,
                            na_filter=False)
            if col not in d.columns:
                print(f"no {col} column, skipped: {f.parent.name}/{name}")
                continue
            d[NEW] = d[col].map(lambda v: MAP.get(str(v), (v, ""))[0])
            changed = int((d[NEW] != d[col]).sum())
            d.to_csv(f, sep="\t", index=False, lineterminator="\n")
            touched += 1
            print(f"{f.parent.name}/{name}: {changed} of {len(d)} rows carry an accepted name "
                  f"differing from the source spelling")

    for src, (acc, evidence) in sorted(MAP.items()):
        rows.append(dict(source_spelling=src, accepted_spelling=acc,
                         confirmed_against=evidence))
    pd.DataFrame(rows).to_csv(OUT / "compound_name_standardisation.tsv", sep="\t", index=False)
    print(f"\n{touched} tables updated; mapping written to "
          f"out/compound_name_standardisation.tsv")


if __name__ == "__main__":
    main()
