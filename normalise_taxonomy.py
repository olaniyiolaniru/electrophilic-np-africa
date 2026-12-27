# -*- coding: utf-8 -*-
"""Normalise the family labels in the released provenance table and recount.

The source database records family labels inconsistently: historical synonyms sit alongside
their accepted names, some records carry several labels separated by a double bar, one carries
a misspelling, and at least one carries a common name that is not a family at all. Counting
distinct strings in that column therefore overcounts families, and the article should quote a
count that survives normalisation rather than a string count.

The synonym map applied here is the one the Supporting Information already declares, extended
to the remaining historical names present in the column. Composite labels are split, each part
is normalised, and labels that are not family names are reported separately rather than
silently dropped.

Inputs:   data/released_sites_annotated.tsv, data/anpdb_annotations.tsv
Outputs:  out/released_taxonomy_normalised.tsv, out/taxonomy_normalisation_summary.tsv,
          out/collection_taxonomy_normalised.tsv

Run:  python normalise_taxonomy.py
Requires: pandas
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "out"
OUT.mkdir(exist_ok=True)

# historical name to accepted name, as declared in the Supporting Information and extended to
# the remaining pre-Cronquist names present in the source column
SYNONYMS = {
    "Compositae": "Asteraceae", "Asteraceae-Compositae": "Asteraceae",
    "Labiatae": "Lamiaceae", "Umbelliferae": "Apiaceae",
    "Leguminosae": "Fabaceae", "Leguminosae/Fabaceae": "Fabaceae",
    "Guttiferae": "Clusiaceae", "Cruciferae": "Brassicaceae",
    "Cruciferae-Brassicaceea": "Brassicaceae", "Cruciferae-Brassicaceae": "Brassicaceae",
    "Gramineae": "Poaceae", "Palmae": "Arecaceae",
    "Sargassaceae-Fucaceae": "Sargassaceae",
}
# labels in the column that are not family names
NOT_A_FAMILY = {"Cypress", "unknown", "Unknown", "n/a", "NA"}


def normalise(label):
    """Split a composite label and return the accepted family names it contains."""
    out, dropped = set(), set()
    for part in str(label).split("||"):
        name = part.strip()
        if not name:
            continue
        name = SYNONYMS.get(name, name)
        if name in NOT_A_FAMILY:
            dropped.add(part.strip())
        else:
            out.add(name)
    return out, dropped


def main():
    rel = pd.read_csv(DATA / "released_sites_annotated.tsv", sep="\t")
    raw_strings = rel.source_family.dropna()

    families, non_families, rows = set(), set(), []
    for r in rel.itertuples():
        fams, dropped = normalise(r.source_family) if pd.notna(r.source_family) else (set(), set())
        families |= fams
        non_families |= dropped
        rows.append(dict(record_id=r.record_id, site_id=getattr(r, "site_id", ""),
                         source_family_as_recorded=r.source_family,
                         families_normalised="; ".join(sorted(fams)),
                         n_families=len(fams),
                         non_family_labels="; ".join(sorted(dropped))))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "released_taxonomy_normalised.tsv", sep="\t", index=False)

    species = rel.source_species.dropna()
    single = species[~species.astype(str).str.contains(r"\|\|")]

    summary = pd.DataFrame([
        dict(quantity="distinct family strings as recorded", value=int(raw_strings.nunique())),
        dict(quantity="distinct accepted families after normalisation", value=len(families)),
        dict(quantity="labels that are not family names", value=len(non_families)),
        dict(quantity="distinct species strings as recorded", value=int(species.nunique())),
        dict(quantity="species strings naming one organism", value=int(single.nunique())),
        dict(quantity="species strings naming more than one organism",
             value=int(species.nunique() - single.nunique())),
    ])
    summary.to_csv(OUT / "taxonomy_normalisation_summary.tsv", sep="\t", index=False)

    # the same normalisation over the whole collection, so that the counts quoted in the
    # article's inventory section are read from a deposited table rather than recomputed
    ann = pd.read_csv(DATA / "anpdb_annotations.tsv", sep="\t")
    coll_all, coll_el, coll_non = set(), set(), set()
    crows = []
    for r in ann.itertuples():
        if not pd.notna(r.family):
            continue
        fams, dropped = normalise(r.family)
        coll_all |= fams
        coll_non |= dropped
        if int(getattr(r, "is_electrophilic", 0) or 0) == 1:
            coll_el |= fams
        crows.append(dict(molecule_id=r.molecule_id, family_as_recorded=r.family,
                          families_normalised="; ".join(sorted(fams)),
                          is_electrophilic=int(getattr(r, "is_electrophilic", 0) or 0),
                          non_family_labels="; ".join(sorted(dropped))))
    pd.DataFrame(crows).to_csv(OUT / "collection_taxonomy_normalised.tsv", sep="\t",
                               index=False)
    coll = pd.DataFrame([
        dict(quantity="collection: distinct family strings as recorded",
             value=int(ann.family.dropna().nunique())),
        dict(quantity="collection: distinct accepted families after normalisation",
             value=len(coll_all)),
        dict(quantity="collection: accepted families among motif-bearing records",
             value=len(coll_el)),
        dict(quantity="collection: labels that are not family names", value=len(coll_non)),
    ])
    summary = pd.concat([summary, coll], ignore_index=True)
    summary.to_csv(OUT / "taxonomy_normalisation_summary.tsv", sep="\t", index=False)

    print(summary.to_string(index=False))
    print(f"\nnon-family labels found: {sorted(non_families)}")
    print(f"accepted families: {len(families)}")


if __name__ == "__main__":
    main()
