#!/usr/bin/env python3
"""Compute STAR mapping summary stats from MultiQC STAR table.

This reproduces the same metrics as src/star_mapped_stats.sh, but reads:
  data/stats/multiqc/star/multiqc_star_data/multiqc_star.txt

Metrics per sample:
- input_reads
- mapped_reads
- mapped_pct
- multimapped_reads
- multimapped_pct
- unmapped_reads
- unmapped_pct

By default, pass1 rows (e.g. SRR123._STARpass1) are excluded so output
matches final STAR pass statistics.
"""

from __future__ import annotations

import argparse
import math
import os
from typing import Iterable, Tuple

import pandas as pd


REQUIRED_COLUMNS = [
    "Sample",
    "total_reads",
    "uniquely_mapped",
    "uniquely_mapped_percent",
    "multimapped",
    "multimapped_percent",
    "multimapped_toomany",
    "multimapped_toomany_percent",
    "unmapped_mismatches",
    "unmapped_tooshort",
    "unmapped_other",
    "unmapped_mismatches_percent",
    "unmapped_tooshort_percent",
    "unmapped_other_percent",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        default="data/stats/multiqc/star/multiqc_star_data/multiqc_star.txt",
        help="Path to MultiQC STAR table (default: %(default)s)",
    )
    parser.add_argument(
        "--include-pass1",
        action="store_true",
        help="Include rows ending in '._STARpass1' (default: excluded)",
    )
    parser.add_argument(
        "--pct-source",
        choices=["counts", "reported"],
        default="counts",
        help=(
            "How to compute *_pct columns: "
            "'counts' = compute from read counts (avoids rounding mismatch), "
            "'reported' = sum percent columns from MultiQC (default: %(default)s)"
        ),
    )
    parser.add_argument(
        "--output-tsv",
        default=None,
        help=(
            "Optional output path for per-sample TSV with columns: "
            "sample,input_reads,mapped_reads,mapped_pct,multimapped_reads,"
            "multimapped_pct,unmapped_reads,unmapped_pct"
        ),
    )
    return parser.parse_args()


def sample_std(values: pd.Series) -> float:
    n = len(values)
    if n <= 1:
        return 0.0
    mean = values.mean()
    return math.sqrt(((values - mean) ** 2).sum() / (n - 1))


def min_with_sample(df: pd.DataFrame, col: str) -> Tuple[float, str]:
    idx = df[col].idxmin()
    row = df.loc[idx]
    return float(row[col]), str(row["sample"])


def max_with_sample(df: pd.DataFrame, col: str) -> Tuple[float, str]:
    idx = df[col].idxmax()
    row = df.loc[idx]
    return float(row[col]), str(row["sample"])


def ensure_columns(df: pd.DataFrame, columns: Iterable[str]) -> None:
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValueError(
            "Missing required columns in MultiQC STAR table: " + ", ".join(missing)
        )


def main() -> None:
    args = parse_args()

    if not os.path.exists(args.input):
        raise FileNotFoundError(f"Input file not found: {args.input}")

    df = pd.read_csv(args.input, sep="\t")
    ensure_columns(df, REQUIRED_COLUMNS)

    if not args.include_pass1:
        df = df[~df["Sample"].astype(str).str.endswith("._STARpass1")].copy()

    if df.empty:
        raise ValueError("No rows available after filtering. Check --include-pass1.")

    out = pd.DataFrame()
    out["sample"] = df["Sample"].astype(str)
    out["input_reads"] = pd.to_numeric(df["total_reads"], errors="raise")

    uniq_reads = pd.to_numeric(df["uniquely_mapped"], errors="raise")
    multi_reads = pd.to_numeric(df["multimapped"], errors="raise")
    too_many_reads = pd.to_numeric(df["multimapped_toomany"], errors="raise")

    uniq_pct = pd.to_numeric(df["uniquely_mapped_percent"], errors="raise")
    multi_pct = pd.to_numeric(df["multimapped_percent"], errors="raise")
    too_many_pct = pd.to_numeric(df["multimapped_toomany_percent"], errors="raise")

    unmap_mm_reads = pd.to_numeric(df["unmapped_mismatches"], errors="raise")
    unmap_short_reads = pd.to_numeric(df["unmapped_tooshort"], errors="raise")
    unmap_other_reads = pd.to_numeric(df["unmapped_other"], errors="raise")

    unmap_mm_pct = pd.to_numeric(df["unmapped_mismatches_percent"], errors="raise")
    unmap_short_pct = pd.to_numeric(df["unmapped_tooshort_percent"], errors="raise")
    unmap_other_pct = pd.to_numeric(df["unmapped_other_percent"], errors="raise")

    out["mapped_reads"] = uniq_reads + multi_reads + too_many_reads
    out["multimapped_reads"] = multi_reads + too_many_reads
    out["unmapped_reads"] = unmap_mm_reads + unmap_short_reads + unmap_other_reads

    if args.pct_source == "reported":
        out["mapped_pct"] = uniq_pct + multi_pct + too_many_pct
        out["multimapped_pct"] = multi_pct + too_many_pct
        out["unmapped_pct"] = unmap_mm_pct + unmap_short_pct + unmap_other_pct
    else:
        out["mapped_pct"] = (out["mapped_reads"] / out["input_reads"]) * 100.0
        out["multimapped_pct"] = (out["multimapped_reads"] / out["input_reads"]) * 100.0
        out["unmapped_pct"] = (out["unmapped_reads"] / out["input_reads"]) * 100.0

    out = out.sort_values("sample").reset_index(drop=True)

    # Print per-sample table (same column order as bash script).
    print(
        "sample\tinput_reads\tmapped_reads\tmapped_pct\tmultimapped_reads\tmultimapped_pct\tunmapped_reads\tunmapped_pct"
    )
    for _, r in out.iterrows():
        print(
            f"{r['sample']}\t{r['input_reads']:.0f}\t{r['mapped_reads']:.0f}\t"
            f"{r['mapped_pct']:.4f}\t{r['multimapped_reads']:.0f}\t"
            f"{r['multimapped_pct']:.4f}\t{r['unmapped_reads']:.0f}\t{r['unmapped_pct']:.4f}"
        )

    if args.output_tsv:
        os.makedirs(os.path.dirname(args.output_tsv) or ".", exist_ok=True)
        out.to_csv(args.output_tsv, sep="\t", index=False, float_format="%.6f")

    n = len(out)

    mean_mapped_pct = out["mapped_pct"].mean()
    sd_mapped_pct = sample_std(out["mapped_pct"])
    min_mapped_pct, min_mapped_pct_sample = min_with_sample(out, "mapped_pct")
    max_mapped_pct, max_mapped_pct_sample = max_with_sample(out, "mapped_pct")

    mean_input_reads = out["input_reads"].mean()
    sd_input_reads = sample_std(out["input_reads"])
    min_input_reads, min_input_reads_sample = min_with_sample(out, "input_reads")
    max_input_reads, max_input_reads_sample = max_with_sample(out, "input_reads")

    mean_mapped_reads = out["mapped_reads"].mean()
    sd_mapped_reads = sample_std(out["mapped_reads"])
    min_mapped_reads, min_mapped_reads_sample = min_with_sample(out, "mapped_reads")
    max_mapped_reads, max_mapped_reads_sample = max_with_sample(out, "mapped_reads")

    mean_multimapped_pct = out["multimapped_pct"].mean()
    sd_multimapped_pct = sample_std(out["multimapped_pct"])
    min_multimapped_pct, min_multimapped_pct_sample = min_with_sample(
        out, "multimapped_pct"
    )
    max_multimapped_pct, max_multimapped_pct_sample = max_with_sample(
        out, "multimapped_pct"
    )

    mean_multimapped_reads = out["multimapped_reads"].mean()
    sd_multimapped_reads = sample_std(out["multimapped_reads"])
    min_multimapped_reads, min_multimapped_reads_sample = min_with_sample(
        out, "multimapped_reads"
    )
    max_multimapped_reads, max_multimapped_reads_sample = max_with_sample(
        out, "multimapped_reads"
    )

    mean_unmapped_pct = out["unmapped_pct"].mean()
    sd_unmapped_pct = sample_std(out["unmapped_pct"])
    min_unmapped_pct, min_unmapped_pct_sample = min_with_sample(out, "unmapped_pct")
    max_unmapped_pct, max_unmapped_pct_sample = max_with_sample(out, "unmapped_pct")

    mean_unmapped_reads = out["unmapped_reads"].mean()
    sd_unmapped_reads = sample_std(out["unmapped_reads"])
    min_unmapped_reads, min_unmapped_reads_sample = min_with_sample(
        out, "unmapped_reads"
    )
    max_unmapped_reads, max_unmapped_reads_sample = max_with_sample(
        out, "unmapped_reads"
    )

    print("\nsummary")
    print(f"n\t{n}")
    print(f"mean_mapped_pct\t{mean_mapped_pct:.4f}")
    print(f"sd_mapped_pct\t{sd_mapped_pct:.4f}")
    print(f"min_mapped_pct\t{min_mapped_pct:.4f}\t{min_mapped_pct_sample}")
    print(f"max_mapped_pct\t{max_mapped_pct:.4f}\t{max_mapped_pct_sample}")
    print(f"range_mapped_pct\t{min_mapped_pct:.4f}\t{max_mapped_pct:.4f}")

    print(f"mean_input_reads\t{mean_input_reads:.2f}")
    print(f"sd_input_reads\t{sd_input_reads:.2f}")
    print(f"min_input_reads\t{min_input_reads:.0f}\t{min_input_reads_sample}")
    print(f"max_input_reads\t{max_input_reads:.0f}\t{max_input_reads_sample}")
    print(f"range_input_reads\t{min_input_reads:.0f}\t{max_input_reads:.0f}")

    print(f"mean_mapped_reads\t{mean_mapped_reads:.2f}")
    print(f"sd_mapped_reads\t{sd_mapped_reads:.2f}")
    print(f"min_mapped_reads\t{min_mapped_reads:.0f}\t{min_mapped_reads_sample}")
    print(f"max_mapped_reads\t{max_mapped_reads:.0f}\t{max_mapped_reads_sample}")
    print(f"range_mapped_reads\t{min_mapped_reads:.0f}\t{max_mapped_reads:.0f}")

    print(f"mean_multimapped_pct\t{mean_multimapped_pct:.4f}")
    print(f"sd_multimapped_pct\t{sd_multimapped_pct:.4f}")
    print(
        f"min_multimapped_pct\t{min_multimapped_pct:.4f}\t{min_multimapped_pct_sample}"
    )
    print(
        f"max_multimapped_pct\t{max_multimapped_pct:.4f}\t{max_multimapped_pct_sample}"
    )
    print(
        f"range_multimapped_pct\t{min_multimapped_pct:.4f}\t{max_multimapped_pct:.4f}"
    )

    print(f"mean_multimapped_reads\t{mean_multimapped_reads:.2f}")
    print(f"sd_multimapped_reads\t{sd_multimapped_reads:.2f}")
    print(
        f"min_multimapped_reads\t{min_multimapped_reads:.0f}\t{min_multimapped_reads_sample}"
    )
    print(
        f"max_multimapped_reads\t{max_multimapped_reads:.0f}\t{max_multimapped_reads_sample}"
    )
    print(
        f"range_multimapped_reads\t{min_multimapped_reads:.0f}\t{max_multimapped_reads:.0f}"
    )

    print(f"mean_unmapped_pct\t{mean_unmapped_pct:.4f}")
    print(f"sd_unmapped_pct\t{sd_unmapped_pct:.4f}")
    print(f"min_unmapped_pct\t{min_unmapped_pct:.4f}\t{min_unmapped_pct_sample}")
    print(f"max_unmapped_pct\t{max_unmapped_pct:.4f}\t{max_unmapped_pct_sample}")
    print(f"range_unmapped_pct\t{min_unmapped_pct:.4f}\t{max_unmapped_pct:.4f}")

    print(f"mean_unmapped_reads\t{mean_unmapped_reads:.2f}")
    print(f"sd_unmapped_reads\t{sd_unmapped_reads:.2f}")
    print(f"min_unmapped_reads\t{min_unmapped_reads:.0f}\t{min_unmapped_reads_sample}")
    print(f"max_unmapped_reads\t{max_unmapped_reads:.0f}\t{max_unmapped_reads_sample}")
    print(f"range_unmapped_reads\t{min_unmapped_reads:.0f}\t{max_unmapped_reads:.0f}")


if __name__ == "__main__":
    main()
