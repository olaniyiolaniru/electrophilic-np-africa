# -*- coding: utf-8 -*-
"""Name every ChEMBL record in the synthetic comparison arm, so the arm can be rebuilt exactly.

The comparison in the article is between a natural-product aggregation and a size-matched set
of bioactive synthetic structures drawn from ChEMBL release 37. The arm existed only as the
SMILES file the motif screen consumed, which left no way for a reader to say which records it
held. This script recovers the identifiers by matching that file against the release's own
chemical representations and writes the manifest.

The manifest, not a seed, is what makes the arm reproducible. A reader selects the listed
chembl_id values from the release file and obtains the arm as published; the structures
themselves are not repeated here, since the release carries them against the same identifiers. Rows that cannot be matched are reported and listed rather than dropped
silently.

The release file is too large to deposit, so it is identified here by name and SHA-256.

Inputs:   the sample SMILES file and chembl_37_chemreps.txt.gz, both given on the command line
          (or SAMPLE_CSV and CHEMBL_CHEMREPS)
Outputs:  out/chembl_arm_manifest.tsv, out/comparison_arm_provenance.tsv,
          out/chembl_arm_unmatched.tsv when any row fails to match

Run:  python chembl_arm_manifest.py <sample csv> <chembl_37_chemreps.txt.gz>
Requires: pandas
"""
import gzip
import hashlib
import os
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

RELEASE = "ChEMBL 37"
RELEASE_FILE = "chembl_37_chemreps.txt.gz"


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def main():
    args = sys.argv[1:]
    sample = Path(args[0]) if args else Path(os.environ.get("SAMPLE_CSV", ""))
    release = Path(args[1]) if len(args) > 1 else Path(os.environ.get("CHEMBL_CHEMREPS", ""))
    if not sample.is_file() or not release.is_file():
        raise SystemExit(__doc__)

    arm = pd.read_csv(sample)
    arm = arm[arm.canonical_smiles.notna()].reset_index(drop=True)
    arm["row"] = arm.index + 1

    with gzip.open(release, "rt", encoding="utf-8") as f:
        full = pd.read_csv(f, sep="\t",
                           usecols=["chembl_id", "canonical_smiles", "standard_inchi_key"])
    full = full[full.canonical_smiles.notna()]
    # one identifier per distinct representation; duplicates in the release are resolved to the
    # lowest identifier so that the mapping is deterministic
    first = (full.sort_values("chembl_id")
                 .drop_duplicates("canonical_smiles", keep="first")
                 .set_index("canonical_smiles"))

    joined = arm.join(first, on="canonical_smiles")
    matched = joined[joined.chembl_id.notna()]
    missing = joined[joined.chembl_id.isna()]

    matched[["row", "chembl_id", "standard_inchi_key"]].to_csv(
        OUT / "chembl_arm_manifest.tsv", sep="\t", index=False)
    if len(missing):
        missing[["row", "canonical_smiles"]].to_csv(
            OUT / "chembl_arm_unmatched.tsv", sep="\t", index=False)

    syn = pd.DataFrame([
        dict(arm="bioactive synthetic", collection=RELEASE, source_file=RELEASE_FILE,
             source_sha256=sha256(release), rows_in_arm=len(arm),
             structures_parsed="", identifiers_recovered=len(matched),
             rows_unmatched=len(missing), identifier_column="chembl_id",
             manifest="out/chembl_arm_manifest.tsv",
             rebuild="select the listed chembl_id values from the release file")])
    # the natural-product arm records its own provenance, so the combined table is written
    # from both rather than carrying a placeholder row for one of them
    npf = OUT / "coconut_arm_provenance.tsv"
    if npf.is_file():
        npr = pd.read_csv(npf, sep="\t")
        npr["rows_in_arm"] = npr["rows_in_file"]
        npr["identifiers_recovered"] = npr["structures_parsed"]
        combined = pd.concat([syn, npr], ignore_index=True)
    else:
        combined = syn
        print("out/coconut_arm_provenance.tsv is absent, so only the synthetic arm is "
              "described; run coconut_arm_manifest.py first")
    cols = ["arm", "collection", "source_file", "source_sha256", "rows_in_arm",
            "structures_parsed", "identifiers_recovered", "rows_unmatched",
            "identifier_column", "manifest", "rebuild"]
    combined.reindex(columns=cols).to_csv(OUT / "comparison_arm_provenance.tsv", sep="\t",
                                          index=False)

    print(f"{len(arm):,} rows in the arm; {len(matched):,} identifiers recovered from "
          f"{RELEASE} ({len(full):,} records in the release)")
    print(f"distinct identifiers: {matched.chembl_id.nunique():,}")
    if len(missing):
        print(f"{len(missing):,} rows did not match a release representation and are listed in "
              f"out/chembl_arm_unmatched.tsv")
    else:
        print("every row in the arm matched a release representation")


if __name__ == "__main__":
    main()
