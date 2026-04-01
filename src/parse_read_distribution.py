#!/usr/bin/env python3
"""Parse RSeQC read_distribution.py outputs into a per-sample summary table.

Outputs columns:
- sample
- exon_tag_count
- intron_tag_count
- intergenic_tag_count
- total_tag_count
- exon_pct
- intron_pct
- intergenic_pct
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


EXON_GROUPS = {"CDS_Exons", "5'UTR_Exons", "3'UTR_Exons"}
INTRON_GROUP = "Introns"
INTERGENIC_GROUP = "Intergenic"


def parse_one(path: Path) -> dict[str, float]:
    exon = 0.0
    intron = 0.0
    intergenic = 0.0

    # Expected data lines look like:
    # Group  Total_bases  Tag_count  Tags/Kb
    # CDS_Exons  ...
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue

            # Split by any run of whitespace to handle variable spacing
            fields = re.split(r"\s+", line)
            if len(fields) < 3:
                continue

            group = fields[0]
            # Skip header-like lines
            if group in {"Group", "Total_assigned_tags", "Total_Assigned_Tags"}:
                continue

            try:
                tag_count = float(fields[2])
            except ValueError:
                continue

            if group in EXON_GROUPS:
                exon += tag_count
            elif group == INTRON_GROUP:
                intron += tag_count
            elif group == INTERGENIC_GROUP:
                intergenic += tag_count

    total = exon + intron + intergenic
    if total == 0:
        exon_pct = intron_pct = intergenic_pct = 0.0
    else:
        exon_pct = 100.0 * exon / total
        intron_pct = 100.0 * intron / total
        intergenic_pct = 100.0 * intergenic / total

    return {
        "exon_tag_count": exon,
        "intron_tag_count": intron,
        "intergenic_tag_count": intergenic,
        "total_tag_count": total,
        "exon_pct": exon_pct,
        "intron_pct": intron_pct,
        "intergenic_pct": intergenic_pct,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    in_dir = args.input_dir
    out_path = args.output

    files = sorted(in_dir.glob("*.read_distribution.txt"))
    if not files:
        raise SystemExit(f"No read_distribution outputs found in: {in_dir}")

    rows: list[dict[str, float | str]] = []
    for f in files:
        sample = f.name.replace(".read_distribution.txt", "")
        stats = parse_one(f)
        rows.append({"sample": sample, **stats})

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "sample",
                "exon_tag_count",
                "intron_tag_count",
                "intergenic_tag_count",
                "total_tag_count",
                "exon_pct",
                "intron_pct",
                "intergenic_pct",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
