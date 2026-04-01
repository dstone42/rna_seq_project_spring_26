#!/usr/bin/env python3
"""Combine STAR `ReadsPerGene.out.tab` files into one gene-by-sample raw count matrix.

Default behavior matches your use case:
- drops STAR summary rows that start with `N_`
- uses column 2 (unstranded counts)

Usage examples:
  python src/combine_star_gene_counts.py
  python src/combine_star_gene_counts.py \
      --input-dir data/aligned/star \
      --output data/stats/star_raw_counts_unstranded.tsv \
      --count-column 2
"""

from __future__ import annotations

import argparse
import glob
import os
from typing import Dict, List, Tuple


def sample_name_from_path(path: str) -> str:
    base = os.path.basename(path)
    suffix = ".ReadsPerGene.out.tab"
    if not base.endswith(suffix):
        raise ValueError(f"Unexpected filename (missing '{suffix}'): {base}")
    return base[: -len(suffix)]


def read_star_counts(path: str, count_col: int) -> Tuple[List[str], Dict[str, int]]:
    genes: List[str] = []
    counts: Dict[str, int] = {}

    with open(path, "r", encoding="utf-8") as fh:
        for line_num, line in enumerate(fh, start=1):
            line = line.rstrip("\n")
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) < 4:
                raise ValueError(
                    f"{path}:{line_num} expected at least 4 tab-separated columns, got {len(parts)}"
                )

            gene_id = parts[0]
            if gene_id.startswith("N_"):
                continue

            try:
                value = int(parts[count_col - 1])
            except ValueError as exc:
                raise ValueError(
                    f"{path}:{line_num} non-integer count in column {count_col}: {parts[count_col - 1]!r}"
                ) from exc

            genes.append(gene_id)
            counts[gene_id] = value

    return genes, counts


def build_matrix(input_dir: str, output_path: str, count_col: int) -> None:
    pattern = os.path.join(input_dir, "*.ReadsPerGene.out.tab")
    files = sorted(glob.glob(pattern))

    if not files:
        raise FileNotFoundError(f"No STAR count files found matching: {pattern}")

    samples = [sample_name_from_path(p) for p in files]

    matrix: Dict[str, Dict[str, int]] = {}
    ref_genes: List[str] | None = None

    for sample, path in zip(samples, files):
        genes, counts = read_star_counts(path, count_col)

        if ref_genes is None:
            ref_genes = genes
        else:
            if genes != ref_genes:
                missing = sorted(set(ref_genes) - set(genes))
                extra = sorted(set(genes) - set(ref_genes))
                msg = [f"Gene list mismatch in {path}"]
                if missing:
                    msg.append(f"  Missing genes (first 5): {missing[:5]}")
                if extra:
                    msg.append(f"  Extra genes (first 5): {extra[:5]}")
                raise ValueError("\n".join(msg))

        matrix[sample] = counts

    assert ref_genes is not None

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as out:
        out.write("gene_id\t" + "\t".join(samples) + "\n")
        for gene in ref_genes:
            row = [gene] + [str(matrix[s][gene]) for s in samples]
            out.write("\t".join(row) + "\n")

    print(f"Wrote {len(ref_genes)} genes x {len(samples)} samples -> {output_path}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        default="data/aligned/star",
        help="Directory containing STAR *.ReadsPerGene.out.tab files (default: %(default)s)",
    )
    parser.add_argument(
        "--output",
        default="data/stats/star_raw_counts_unstranded.tsv",
        help="Output TSV path for merged counts matrix (default: %(default)s)",
    )
    parser.add_argument(
        "--count-column",
        type=int,
        default=2,
        choices=[2, 3, 4],
        help="STAR count column: 2=unstranded, 3/4=stranded (default: %(default)s)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    build_matrix(args.input_dir, args.output, args.count_column)


if __name__ == "__main__":
    main()
