#!/usr/bin/env python3
"""Convert GEO's wide dense count table to gzipped 10x-style sparse files.

The converter is intentionally standard-library-only. It scans the input twice:
the first pass obtains dimensions and the exact non-zero count required by the
Matrix Market header; the second writes sparse triplets. Peak memory is bounded
by one gene row rather than the full 33,694 x 63,689 dense table.
"""

from __future__ import annotations

import argparse
import gzip
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--expected-genes", type=int)
    parser.add_argument("--expected-cells", type=int)
    parser.add_argument("--max-rows", type=int, default=None, help=argparse.SUPPRESS)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def split_line(line: str) -> List[str]:
    return line.rstrip("\r\n").split("\t")


def scan_input(
    input_path: Path,
    expected_cells: Optional[int],
    max_rows: Optional[int],
) -> Tuple[List[str], List[str], int]:
    genes: List[str] = []
    nnz = 0
    with gzip.open(input_path, "rt", encoding="utf-8", newline="") as handle:
        header = split_line(handle.readline())
        if not header or header[0] != "Index":
            raise ValueError("Expected 'Index' as the first header field")
        barcodes = header[1:]
        if expected_cells is not None and len(barcodes) != expected_cells:
            raise ValueError(
                f"Expected {expected_cells} cells but found {len(barcodes)}"
            )
        if len(set(barcodes)) != len(barcodes):
            raise ValueError("Cell identifiers in the count header are not unique")

        expected_fields = len(header)
        for row_number, line in enumerate(handle, start=1):
            if max_rows is not None and row_number > max_rows:
                break
            fields = split_line(line)
            if len(fields) != expected_fields:
                raise ValueError(
                    f"Gene row {row_number} has {len(fields)} fields; "
                    f"expected {expected_fields}"
                )
            genes.append(fields[0])
            nnz += sum(value != "0" for value in fields[1:])
            if row_number % 1000 == 0:
                print(
                    f"Pass 1: scanned {row_number:,} genes; nnz={nnz:,}",
                    file=sys.stderr,
                    flush=True,
                )
    return barcodes, genes, nnz


def write_matrix(
    input_path: Path,
    output_path: Path,
    n_genes: int,
    n_cells: int,
    nnz: int,
    max_rows: Optional[int],
) -> None:
    with gzip.open(input_path, "rt", encoding="utf-8", newline="") as source:
        source_header = split_line(source.readline())
        if len(source_header) - 1 != n_cells:
            raise ValueError("Input header changed between conversion passes")

        with gzip.open(
            output_path, "wt", encoding="ascii", newline="\n", compresslevel=1
        ) as target:
            target.write("%%MatrixMarket matrix coordinate integer general\n")
            target.write("% Generated from the GEO wide raw UMI table\n")
            target.write(f"{n_genes} {n_cells} {nnz}\n")

            written_nnz = 0
            written_rows = 0
            for row_number, line in enumerate(source, start=1):
                if max_rows is not None and row_number > max_rows:
                    break
                fields = split_line(line)
                entries: List[str] = []
                for column_number, value in enumerate(fields[1:], start=1):
                    if value == "0":
                        continue
                    if not value.isdigit():
                        raise ValueError(
                            f"Non-integer count at gene row {row_number}, "
                            f"cell column {column_number}: {value!r}"
                        )
                    entries.append(f"{row_number} {column_number} {value}\n")
                target.write("".join(entries))
                written_nnz += len(entries)
                written_rows = row_number
                if row_number % 1000 == 0:
                    print(
                        f"Pass 2: wrote {row_number:,} genes; "
                        f"nnz={written_nnz:,}/{nnz:,}",
                        file=sys.stderr,
                        flush=True,
                    )

    if written_rows != n_genes or written_nnz != nnz:
        raise ValueError(
            "Sparse output validation failed: "
            f"rows={written_rows}/{n_genes}, nnz={written_nnz}/{nnz}"
        )


def write_lines_gzip(path: Path, lines: List[str]) -> None:
    with gzip.open(path, "wt", encoding="utf-8", newline="\n") as handle:
        handle.writelines(lines)


def main() -> int:
    args = parse_args()
    input_path = args.input.resolve()
    output_dir = args.output_dir.resolve()
    if not input_path.is_file():
        raise FileNotFoundError(input_path)
    output_dir.mkdir(parents=True, exist_ok=True)

    outputs: Dict[str, Path] = {
        "matrix": output_dir / "matrix.mtx.gz",
        "features": output_dir / "features.tsv.gz",
        "barcodes": output_dir / "barcodes.tsv.gz",
    }
    if not args.force and any(path.exists() for path in outputs.values()):
        raise FileExistsError(
            "Sparse output already exists. Re-run with --force to replace it."
        )

    temporary = {name: path.with_name(path.name + ".tmp") for name, path in outputs.items()}
    for path in temporary.values():
        if path.exists():
            path.unlink()

    try:
        barcodes, genes, nnz = scan_input(
            input_path,
            expected_cells=args.expected_cells,
            max_rows=args.max_rows,
        )
        if (
            args.expected_genes is not None
            and args.max_rows is None
            and len(genes) != args.expected_genes
        ):
            raise ValueError(
                f"Expected {args.expected_genes} genes but found {len(genes)}"
            )

        print(
            f"Writing {len(genes):,} x {len(barcodes):,} matrix with {nnz:,} entries",
            file=sys.stderr,
            flush=True,
        )
        write_matrix(
            input_path,
            temporary["matrix"],
            n_genes=len(genes),
            n_cells=len(barcodes),
            nnz=nnz,
            max_rows=args.max_rows,
        )
        write_lines_gzip(
            temporary["features"],
            [f"{gene}\t{gene}\tGene Expression\n" for gene in genes],
        )
        write_lines_gzip(
            temporary["barcodes"],
            [f"{barcode}\n" for barcode in barcodes],
        )

        for name, final_path in outputs.items():
            os.replace(temporary[name], final_path)
    finally:
        for path in temporary.values():
            if path.exists():
                path.unlink()

    print("Sparse conversion complete", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
