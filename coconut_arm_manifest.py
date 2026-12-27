# -*- coding: utf-8 -*-
"""Name every COCONUT record in the natural-product comparison arm.

The natural-product arm of the comparison is the whole COCONUT release of September 2024 as
distributed, with no sampling, so the arm is defined by the release file itself. The release is
too large to deposit, so this script writes the identifier manifest that stands in for it: one
row per record entering the screen, with the identifier and the InChIKey, plus the file's
SHA-256 so that a reader can confirm they hold the same release.

Records that fail to parse are listed separately, so the count of parsed structures quoted in
the article can be checked rather than taken on trust.

Inputs:   the COCONUT export (path on the command line or COCONUT_CSV)
Outputs:  out/coconut_arm_manifest.tsv, out/coconut_arm_unparsed.tsv,
          out/coconut_arm_provenance.tsv

Run:  python coconut_arm_manifest.py /path/to/coconut-09-2024.csv
Requires: pandas, rdkit
"""
import hashlib
import os
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

COLLECTION = "COCONUT, release of September 2024"
CHUNK = 50000


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("COCONUT_CSV")
    if not src or not Path(src).is_file():
        raise SystemExit(__doc__)
    src = Path(src)

    kept, unparsed, total = [], [], 0
    for part in pd.read_csv(src, chunksize=CHUNK, low_memory=False):
        total += len(part)
        for r in part.itertuples():
            smi = getattr(r, "canonical_smiles", None)
            ident = getattr(r, "identifier", "")
            key = getattr(r, "standard_inchi_key", "")
            if not isinstance(smi, str) or Chem.MolFromSmiles(smi) is None:
                unparsed.append(dict(identifier=ident, standard_inchi_key=key,
                                     canonical_smiles=smi))
            else:
                kept.append(dict(identifier=ident, standard_inchi_key=key))

    pd.DataFrame(kept).to_csv(OUT / "coconut_arm_manifest.tsv", sep="\t", index=False)
    pd.DataFrame(unparsed).to_csv(OUT / "coconut_arm_unparsed.tsv", sep="\t", index=False)
    pd.DataFrame([dict(arm="natural products", collection=COLLECTION, source_file=src.name,
                       source_sha256=sha256(src), rows_in_file=total,
                       structures_parsed=len(kept), rows_unparsed=len(unparsed),
                       identifier_column="identifier",
                       manifest="out/coconut_arm_manifest.tsv",
                       rebuild="the whole release enters the screen; no sampling is applied")
                  ]).to_csv(OUT / "coconut_arm_provenance.tsv", sep="\t", index=False)

    print(f"{total:,} rows in {src.name}; {len(kept):,} structures parsed, "
          f"{len(unparsed):,} unparsed")
    print("manifest: out/coconut_arm_manifest.tsv")


if __name__ == "__main__":
    main()
