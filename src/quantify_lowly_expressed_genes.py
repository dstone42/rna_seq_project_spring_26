#!/usr/bin/env python3
"""Quantify lowly expressed genes per sample from a raw RNA-seq counts matrix.

Expected matrix format:
- Rows are genes, columns are samples.
- First column is gene ID (default behavior), remaining columns are raw counts.

Outputs:
1) Per-sample table with number and percent of lowly expressed genes.
2) One-row summary table with mean/median across samples.

Example:
  python src/quantify_lowly_expressed_genes.py \
      --counts data/stats/star_raw_counts_unstranded.tsv \
      --outdir data/stats/low_expression \
      --threshold 10
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def infer_sep(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix == ".csv":
        return ","
    return "\t"


def load_counts(counts_path: Path, sep: str, gene_col: str | None) -> pd.DataFrame:
    df = pd.read_csv(counts_path, sep=sep)
    if df.shape[1] < 2:
        raise ValueError("Counts matrix must include a gene column plus at least one sample column.")

    if gene_col is None:
        gene_col = df.columns[0]
    elif gene_col not in df.columns:
        raise ValueError(
            f"--gene-col '{gene_col}' not found in file. Available columns: {list(df.columns)}"
        )

    counts = df.set_index(gene_col)
    if counts.columns.duplicated().any():
        dups = counts.columns[counts.columns.duplicated()].tolist()
        raise ValueError(f"Duplicate sample column names found: {dups}")

    counts = counts.apply(pd.to_numeric, errors="raise")
    if (counts < 0).any().any():
        raise ValueError("Counts matrix contains negative values, which is invalid for raw counts.")

    if counts.index.duplicated().any():
        n_dup = int(counts.index.duplicated().sum())
        print(f"[warn] Found {n_dup} duplicated gene IDs. Keeping all rows as provided.")

    return counts


def quantify_low_expression(
    counts: pd.DataFrame,
    threshold: float,
    inclusive: bool,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    if inclusive:
        low_mask = counts <= threshold
        comparator = "<="
    else:
        low_mask = counts < threshold
        comparator = "<"

    n_total = counts.shape[0]
    n_low = low_mask.sum(axis=0).astype(int)
    pct_low = (n_low / n_total * 100.0).round(3)

    per_sample = pd.DataFrame(
        {
            "sample": counts.columns,
            "n_genes_total": n_total,
            "n_low_genes": n_low.values,
            "pct_low_genes": pct_low.values,
        }
    )

    summary = pd.DataFrame(
        [
            {
                "threshold": threshold,
                "comparison": comparator,
                "n_samples": counts.shape[1],
                "n_genes_total": n_total,
                "mean_n_low_genes": float(n_low.mean()),
                "median_n_low_genes": float(n_low.median()),
                "std_n_low_genes": float(n_low.std(ddof=1)) if len(n_low) > 1 else 0.0,
                "mean_pct_low_genes": float(pct_low.mean()),
                "median_pct_low_genes": float(pct_low.median()),
                "std_pct_low_genes": float(pct_low.std(ddof=1)) if len(pct_low) > 1 else 0.0,
            }
        ]
    )

    return per_sample, summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--counts",
        required=True,
        type=Path,
        help="Path to raw counts matrix (TSV/CSV).",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("data/stats/low_expression"),
        help="Output directory for result tables (default: %(default)s)",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=10,
        help="Low-expression threshold on raw counts (default: %(default)s)",
    )
    parser.add_argument(
        "--inclusive",
        action="store_true",
        help="Use <= threshold instead of < threshold.",
    )
    parser.add_argument(
        "--gene-col",
        default=None,
        help="Gene ID column name (default: first column).",
    )
    parser.add_argument(
        "--sep",
        default=None,
        choices=[",", "\\t"],
        help="Input delimiter. Default: infer from extension (.csv -> ',', else tab).",
    )
    parser.add_argument(
        "--prefix",
        default="low_expression",
        help="Prefix for output filenames (default: %(default)s)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    if not args.counts.exists():
        raise FileNotFoundError(f"Counts matrix not found: {args.counts}")

    sep = args.sep if args.sep is not None else infer_sep(args.counts)
    counts = load_counts(args.counts, sep=sep, gene_col=args.gene_col)

    per_sample, summary = quantify_low_expression(
        counts=counts,
        threshold=args.threshold,
        inclusive=args.inclusive,
    )

    args.outdir.mkdir(parents=True, exist_ok=True)
    per_sample_path = args.outdir / f"{args.prefix}_per_sample.tsv"
    summary_path = args.outdir / f"{args.prefix}_summary.tsv"

    per_sample.to_csv(per_sample_path, sep="\t", index=False)
    summary.to_csv(summary_path, sep="\t", index=False)

    print(f"[ok] Wrote per-sample table: {per_sample_path}")
    print(f"[ok] Wrote summary table:    {summary_path}")
    print("\nQuick summary:")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
