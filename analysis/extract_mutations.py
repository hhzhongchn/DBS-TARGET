#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Extract and summarize mutations from VarDict + ANNOVAR results.

Input:
- Sample sheet with explicit paths to ANNOVAR multianno files

Output:
- Long-format mutation table
- Wide-format hotspot mutation table
"""

import argparse
from pathlib import Path
from datetime import datetime
from io import StringIO
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd


# ==================================================
# Core class
# ==================================================
class VardictAnnovarV2:
    """
    Parse VarDict ANNOVAR v2 results for a single sample.
    """

    def __init__(self, sample_name: str, panel_name: str, annovar_file: Path):
        self.sample_name = sample_name
        self.panel_name = panel_name
        self.annovar_file = annovar_file

        if not self.annovar_file.exists():
            raise FileNotFoundError(f"ANNOVAR file not found: {self.annovar_file}")

        self.df = self._parse_annovar(self.annovar_file)

    @staticmethod
    def _parse_annovar(txt_file: Path) -> pd.DataFrame:
        df0 = pd.read_csv(txt_file, sep="\t", dtype=str)

        # keep functional annotations only
        df1 = df0.loc[df0["AAChange.refGene"] != ".", :]

        rows = []
        for _, row in df1.iterrows():
            fmt_keys = row["Otherinfo9"].split(":")
            fmt_vals = row["Otherinfo10"].split(":")
            fmt = dict(zip(fmt_keys, fmt_vals))

            for ann in row["AAChange.refGene"].split(","):
                ann_fields = ann.split(":")

                rec = row[
                    [
                        "Chr",
                        "Start",
                        "End",
                        "Ref",
                        "Alt",
                        "Otherinfo1",
                        "Otherinfo2",
                        "Otherinfo3",
                        "Otherinfo4",
                        "Otherinfo5",
                    ]
                ].copy()

                rec["Gene"] = ann_fields[0]
                rec["Transcript"] = ann_fields[1]
                rec["Exon"] = ann_fields[2]
                rec["HGVS_C"] = ann_fields[3]
                rec["HGVS_P"] = ann_fields[4] if len(ann_fields) > 4 else "."

                rec["DP"] = fmt.get("DP", ".")
                rec["VD"] = fmt.get("VD", ".")
                rec["AD"] = (
                    fmt.get("AD", ".").split(",")[1] if "AD" in fmt else "."
                )
                rec["AF"] = fmt.get("AF", ".")

                rows.append(rec)

        return pd.DataFrame(rows)


# ==================================================
# Hotspot definition
# ==================================================
HOTSPOT_MUTATIONS = """
NO|Gene|HGVS_P
1|NRAS|p.Q61K
2|PIK3CA|p.E545K
3|EGFR|p.L858R
4|EGFR|p.T790M
5|EGFR|p.G719S
6|EGFR|p.L747_T751del
7|EGFR|p.E746_A750del
8|BRAF|p.V600E
9|KRAS|p.G12D
10|KRAS|p.G13D
11|KRAS|p.A146T
"""


# ==================================================
# Utilities
# ==================================================
def parse_one_sample(args):
    sample, panel, annovar_file = args
    return VardictAnnovarV2(sample, panel, annovar_file)


def agg_join_unique(values):
    return "|".join(sorted(set(map(str, values))))


# ==================================================
# Main
# ==================================================
def main():
    parser = argparse.ArgumentParser(
        description="Extract mutations from VarDict ANNOVAR results"
    )
    parser.add_argument(
        "--sample-sheet",
        required=True,
        help="CSV file with columns: Sample, Panel, AnnovarFile",
    )
    parser.add_argument(
        "--out",
        default="vardict_annovar_v2.results.xlsx",
        help="Output Excel file",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=8,
        help="Number of parallel processes",
    )

    args = parser.parse_args()

    sample_sheet = pd.read_csv(args.sample_sheet)

    required_cols = {"Sample", "Panel", "AnnovarFile"}
    if not required_cols.issubset(sample_sheet.columns):
        raise ValueError(
            f"Sample sheet must contain columns: {required_cols}"
        )

    print(f"[{datetime.now()}] Parsing samples ...")

    objs = []
    with ProcessPoolExecutor(args.threads) as exe:
        futures = [
            exe.submit(
                parse_one_sample,
                (
                    row["Sample"],
                    row["Panel"],
                    Path(row["AnnovarFile"]),
                ),
            )
            for _, row in sample_sheet.iterrows()
        ]

        for fut in as_completed(futures):
            objs.append(fut.result())

    # --------------------------------------------------
    # Long-format table (all mutations)
    # --------------------------------------------------
    long_tables = []
    for obj in objs:
        df = obj.df.copy()
        df.insert(0, "Panel", obj.panel_name)
        df.insert(0, "Sample", obj.sample_name)
        long_tables.append(df)

    df_long = pd.concat(long_tables, ignore_index=True)

    # --------------------------------------------------
    # Hotspot mutation tables
    # --------------------------------------------------
    muts_df = pd.read_csv(StringIO(HOTSPOT_MUTATIONS), sep="|")

    hotspot_rows = []
    for obj in objs:
        df_a = obj.df.copy()
        df_b = pd.merge(
            muts_df,
            df_a,
            how="left",
            on=["Gene", "HGVS_P"],
        )
        df_b.insert(0, "Panel", obj.panel_name)
        df_b.insert(0, "Sample", obj.sample_name)
        hotspot_rows.append(df_b)

    df_hotspot_long = pd.concat(hotspot_rows, ignore_index=True)

    df_hotspot_wide = (
        df_hotspot_long.pivot_table(
            index="Sample",
            columns="NO",
            values="AF",
            aggfunc=agg_join_unique,
        )
        .reset_index()
    )

    # --------------------------------------------------
    # Output
    # --------------------------------------------------
    print(f"[{datetime.now()}] Writing output ...")
    with pd.ExcelWriter(args.out) as writer:
        df_long.to_excel(writer, sheet_name="all_mutations", index=False)
        df_hotspot_long.to_excel(
            writer, sheet_name="hotspot_long", index=False
        )
        df_hotspot_wide.to_excel(
            writer, sheet_name="hotspot_wide", index=False
        )

    print(f"[{datetime.now()}] Done")


if __name__ == "__main__":
    main()
