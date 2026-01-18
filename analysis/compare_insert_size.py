#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Compare insert size distributions between two samples using KDE
and compute overlap coefficient.

This script is intended for analysis-level usage (figure generation),
not pipeline execution.

Author: huahuazhong
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import gaussian_kde
from scipy.integrate import simpson


class InsertSizeComparator:
    def __init__(
        self,
        file1,
        file2,
        label="Sample",
        label1="Sample1",
        label2="Sample2",
        xmin=0,
        xmax=350,
        bins=351,
        bw_method=0.5,
        outs="outs",
        peak_lines=(145, 166),
    ):
        self.file1 = Path(file1)
        self.file2 = Path(file2)
        self.label = label
        self.label1 = label1
        self.label2 = label2
        self.xmin = xmin
        self.xmax = xmax
        self.bins = bins
        self.bw_method = bw_method
        self.outs = Path(outs)
        self.peak_lines = peak_lines

        self.outs.mkdir(parents=True, exist_ok=True)

        self.x = np.linspace(self.xmin, self.xmax, self.bins)
        self.x1 = self._load_and_expand(self.file1)
        self.x2 = self._load_and_expand(self.file2)

        self.f1 = None
        self.f2 = None
        self.overlap = None

    @staticmethod
    def _load_and_expand(filepath):
        """
        Load BED-like fragment file and compute insert size.
        Expected columns: chrom, start, end, read(optional)
        """
        df = pd.read_csv(
            filepath,
            sep="\t",
            header=None,
            usecols=[0, 1, 2],
            names=["chrom", "start", "end"],
        )
        insert_size = (df["end"] - df["start"]).astype(int)
        return insert_size.values

    def compute_kde(self):
        kde1 = gaussian_kde(self.x1, bw_method=self.bw_method)
        kde2 = gaussian_kde(self.x2, bw_method=self.bw_method)

        f1 = kde1(self.x)
        f2 = kde2(self.x)

        # Normalize density
        f1 /= simpson(y=f1, x=self.x)
        f2 /= simpson(y=f2, x=self.x)

        self.f1 = f1
        self.f2 = f2

    def compute_overlap(self):
        if self.f1 is None or self.f2 is None:
            self.compute_kde()
        self.overlap = simpson(
            y=np.minimum(self.f1, self.f2),
            x=self.x
        )
        return self.overlap

    def plot(self):
        if self.overlap is None:
            self.compute_overlap()

        sns.set(style="whitegrid")
        plt.figure(figsize=(8, 6))

        plt.plot(self.x, self.f1, lw=2, label=self.label1)
        plt.plot(self.x, self.f2, lw=2, label=self.label2)

        plt.fill_between(
            self.x,
            np.minimum(self.f1, self.f2),
            alpha=0.25,
            label="Overlap area"
        )

        # Peak reference lines
        ymax = max(self.f1.max(), self.f2.max())
        for p in self.peak_lines:
            plt.axvline(p, lw=1, linestyle="--", color="black", alpha=0.8)
            plt.text(
                p,
                ymax,
                f"{p} bp",
                ha="center",
                va="bottom",
                fontsize=9
            )

        plt.xlim(self.xmin, self.xmax)
        plt.ylim(bottom=0)
        plt.xlabel("Insert Size (bp)")
        plt.ylabel("Density")
        plt.title(
            f"{self.label}\n"
            f"Insert Size KDE (Overlap = {self.overlap:.4f})",
            weight="bold"
        )
        plt.legend()

        plt.tight_layout()

        fig_path = self.outs / f"InsertSizeComparator.{self.label}.pdf"
        plt.savefig(fig_path, bbox_inches="tight")
        plt.close()

        # Export density table
        df = pd.DataFrame({
            "InsertSize": self.x,
            self.label1: self.f1,
            self.label2: self.f2,
        })
        df.to_excel(
            self.outs / f"InsertSizeComparator.{self.label}.xlsx",
            index=False
        )

    def run(self):
        self.compute_kde()
        self.compute_overlap()
        self.plot()
        return self.overlap


# -------------------------
# Batch analysis interface
# -------------------------

def run_batch(
    sample_sheet,
    file1_col,
    file2_col,
    label_col=None,
    label1="Sample1",
    label2="Sample2",
    outs="outs",
    processes=4,
    **kwargs,
):
    from multiprocessing import Pool
    from tqdm import tqdm

    def _run_one(row):
        label = row[label_col] if label_col else f"{row[file1_col]}_vs_{row[file2_col]}"
        comp = InsertSizeComparator(
            row[file1_col],
            row[file2_col],
            label=label,
            label1=label1,
            label2=label2,
            outs=outs,
            **kwargs,
        )
        return comp.run()

    tasks = [row for _, row in sample_sheet.iterrows()]
    results = []

    with Pool(processes=processes) as pool:
        for r in tqdm(pool.imap_unordered(_run_one, tasks), total=len(tasks)):
            results.append(r)

    return results
