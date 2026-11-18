"""Verify downloaded public inputs from the versioned SHA-256 manifest."""

import argparse
import csv
import hashlib
from pathlib import Path
import sys


ACCESSIONS = ("E-MTAB-12862", "GSE251845", "GSE132465", "GSE294300")
MANIFEST = Path(__file__).resolve().parents[1] / "provenance/public_inputs_v1.tsv"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accession", choices=ACCESSIONS)
    parser.add_argument("--root", type=Path, default=Path.cwd(),
                        help="directory containing the downloaded data (default: current directory)")
    args = parser.parse_args()
    with MANIFEST.open(encoding="utf-8", newline="") as manifest:
        records = [row for row in csv.DictReader(manifest, delimiter="\t")
                   if row["accession"] == args.accession]
    if not records:
        parser.error(f"No manifest entries for {args.accession}")

    failures = 0
    for row in records:
        path = args.root / row["path"]
        try:
            if not path.is_file():
                raise ValueError("missing or not a regular file")
            size = path.stat().st_size
            if size != int(row["bytes"]):
                raise ValueError(f"expected {row['bytes']} bytes, found {size}")
            with path.open("rb") as handle:
                observed = hashlib.file_digest(handle, "sha256").hexdigest()
            if observed != row["sha256"]:
                raise ValueError(f"SHA-256 mismatch (found {observed}, expected {row['sha256']})")
        except (OSError, ValueError) as error:
            print(f"{row['path']}: {error}", file=sys.stderr)
            failures += 1

    print(f"{args.accession}: {len(records) - failures}/{len(records)} files verified")
    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
