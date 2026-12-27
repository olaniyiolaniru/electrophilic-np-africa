# -*- coding: utf-8 -*-
"""Flag released records whose recorded source organism is not chemotaxonomically credible.

The collection records a source organism for every structure, and the identity policy of the
annotation covers one kind of disagreement: a source name that does not match the structure it
is attached to. A second kind is possible and is not covered by it, where the name and the
structure agree with one another but the recorded organism does not produce that class of
compound. A reader taking a compound from the shortlist for measurement would act on that
record, so it is flagged here rather than left to be noticed.

The screen is by inspection of the released shortlist against the biosynthesis attributed to
each recorded source, not an automated test, and the result is declared below so that it can be
disputed on the evidence. One record is flagged. Its computed chemistry is unaffected, since
the structure and not the source record enters the calculation.

Every field is read as text and written back unchanged, so the only difference from the input
table is the column added here, line endings included. Reading a column of integers that carries blanks as numbers and
writing it back would reformat it.

Inputs:   data/released_sites_annotated.tsv, data/selection_pool.tsv
Outputs:  a source_provenance column added in place to both tables, and
          out/source_provenance_flags.tsv

Run:  python source_provenance_flags.py
Requires: pandas
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "out"
OUT.mkdir(exist_ok=True)
COLUMN = "source_provenance"
CLEAR = "no conflict recorded"

# compound name as released, to the reason the recorded source is not credible
FLAGS = {
    "[9]-shogaol":
        "recorded source Rosmarinus eriocalyx (Lamiaceae); shogaols are Zingiber "
        "constituents and no Lamiaceae source is reported for them, so the source record "
        "should not be relied on. The source string also lacks the space between genus and "
        "epithet. The structure, the identifier and the computed energy are unaffected.",
}
# the shortlist tier that was screened, so the scope of the screen is on the record
SCREENED = "enone sites carrying no fragment-fidelity flag"


def main():
    rows = []
    for name in ("released_sites_annotated.tsv", "selection_pool.tsv"):
        copies = [f for f in (DATA / name, OUT / name) if f.is_file()]
        if not copies:
            print(f"absent, skipped: {name}")
            continue
        for f in copies:
            d = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False,
                            na_filter=False)
            if "compound" not in d.columns:
                print(f"no compound column, skipped: {f.parent.name}/{name}")
                continue
            d[COLUMN] = d["compound"].map(lambda v: FLAGS.get(str(v), CLEAR))
            flagged = int((d[COLUMN] != CLEAR).sum())
            d.to_csv(f, sep="\t", index=False, lineterminator="\n")
            print(f"{f.parent.name}/{name}: {flagged} of {len(d)} rows flagged")

    for name, reason in sorted(FLAGS.items()):
        rows.append(dict(compound=name, screened_tier=SCREENED, reason=reason))
    pd.DataFrame(rows).to_csv(OUT / "source_provenance_flags.tsv", sep="\t", index=False)
    print(f"\n{len(rows)} record flagged; written to out/source_provenance_flags.tsv")


if __name__ == "__main__":
    main()
