#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May 12 18:17:42 2026

@author: rafaella
"""

from __future__ import annotations

import tqdm
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from pathlib import Path
from datetime import datetime
from typing import Dict, Iterable, List, Tuple, Optional
from random import sample


#Load datasets
datasetsDF = pd.read_csv('publication_figures/Datasets_Paper.xlsx')
datasets = datasetsDF.name
methods = ['WGS', 'exomeSeq', 'RNAseq']
        
base_colors = {
    'WGS': '#6D91CB',
    'exomeSeq': '#F37B8F',
    'RNAseq': '#1BB1AA',
    'Exonic': '#8FD1BC',
    'Intronic': '#AFA4CD',
    'Intergenic': '#FBB463'
    }
    
#%% CPU hours

TIME_FORMAT = "%m/%d/%y %H:%M:%S"


def get_cpu_estimate_table() -> pd.DataFrame:
    """
    Return a table with estimated CPU usage per step across both pipelines.

    Assumption used here:
    - MarkDuplicates is always GATK MarkDuplicates in your runs.
    """
    rows = [
        {
            "pipeline": "RNAseq",
            "step": "MarkDuplicates",
            "log_label": "marking duplicates",
            "estimated_cpus": 2.0,
            "notes": "GATK MarkDuplicates; low-to-moderate CPU usage",
        },
        {
            "pipeline": "RNAseq",
            "step": "SplitNCigarReads",
            "log_label": "SplitNCigarReads",
            "estimated_cpus": 1.0,
            "notes": "generally near single-threaded",
        },
        {
            "pipeline": "RNAseq",
            "step": "AddOrReplaceReadGroups",
            "log_label": None,
            "estimated_cpus": 1.0,
            "notes": "not separately timed in time.txt",
        },
        {
            "pipeline": "RNAseq",
            "step": "BaseRecalibrator",
            "log_label": "BaseRecalibrator",
            "estimated_cpus": 1.0,
            "notes": "generally near single-threaded in this script",
        },
        {
            "pipeline": "RNAseq",
            "step": "ApplyBQSR",
            "log_label": "ApplyBQSR",
            "estimated_cpus": 1.0,
            "notes": "generally near single-threaded in this script",
        },
        {
            "pipeline": "RNAseq",
            "step": "HaploTypeCaller",
            "log_label": "HaploTypeCaller",
            "estimated_cpus": 6.0,
            "notes": "main CPU-heavy step; estimate only",
        },
        {
            "pipeline": "RNAseq",
            "step": "VariantFiltration",
            "log_label": "VariantFiltration",
            "estimated_cpus": 1.0,
            "notes": "short and usually low parallelism",
        },
        {
            "pipeline": "exomeSeq",
            "step": "MarkDuplicates",
            "log_label": "marking duplicates",
            "estimated_cpus": 2.0,
            "notes": "GATK MarkDuplicates; low-to-moderate CPU usage",
        },
        {
            "pipeline": "exomeSeq",
            "step": "AddOrReplaceReadGroups",
            "log_label": None,
            "estimated_cpus": 1.0,
            "notes": "not separately timed in time.txt",
        },
        {
            "pipeline": "exomeSeq",
            "step": "BaseRecalibrator",
            "log_label": "BaseRecalibrator",
            "estimated_cpus": 1.0,
            "notes": "generally near single-threaded in this script",
        },
        {
            "pipeline": "exomeSeq",
            "step": "ApplyBQSR",
            "log_label": "ApplyBQSR",
            "estimated_cpus": 1.0,
            "notes": "generally near single-threaded in this script",
        },
        {
            "pipeline": "exomeSeq",
            "step": "HaploTypeCaller",
            "log_label": "HaploTypeCaller",
            "estimated_cpus": 7.0,
            "notes": "timed block includes HaplotypeCaller + GenotypeGVCFs",
        },
        {
            "pipeline": "exomeSeq",
            "step": "GenotypeGVCFs",
            "log_label": None,
            "estimated_cpus": 3.0,
            "notes": "exists in script but folded into HaploTypeCaller timed block",
        },
        {
            "pipeline": "exomeSeq",
            "step": "VariantFiltration",
            "log_label": "VariantFiltration",
            "estimated_cpus": 1.0,
            "notes": "short and usually low parallelism",
        },
        {
            "pipeline": "WGS",
            "step": "MarkDuplicates",
            "log_label": "marking duplicates",
            "estimated_cpus": 2.0,
            "notes": "GATK MarkDuplicates; low-to-moderate CPU usage",
        },
        {
            "pipeline": "WGS",
            "step": "AddOrReplaceReadGroups",
            "log_label": None,
            "estimated_cpus": 1.0,
            "notes": "not separately timed in time.txt",
        },
        {
            "pipeline": "WGS",
            "step": "BaseRecalibrator",
            "log_label": "BaseRecalibrator",
            "estimated_cpus": 1.0,
            "notes": "generally near single-threaded in this script",
        },
        {
            "pipeline": "WGS",
            "step": "ApplyBQSR",
            "log_label": "ApplyBQSR",
            "estimated_cpus": 1.0,
            "notes": "generally near single-threaded in this script",
        },
        {
            "pipeline": "WGS",
            "step": "HaploTypeCaller",
            "log_label": "HaploTypeCaller",
            "estimated_cpus": 7.0,
            "notes": "timed block includes HaplotypeCaller + GenotypeGVCFs",
        },
        {
            "pipeline": "WGS",
            "step": "GenotypeGVCFs",
            "log_label": None,
            "estimated_cpus": 3.0,
            "notes": "exists in script but folded into HaploTypeCaller timed block",
        },
        {
            "pipeline": "WGS",
            "step": "VariantFiltration",
            "log_label": "VariantFiltration",
            "estimated_cpus": 1.0,
            "notes": "short and usually low parallelism",
        },
    ]
    return pd.DataFrame(rows)


def get_default_cpu_map() -> Dict[str, Dict[str, float]]:
    """
    Return per-method CPU estimates keyed by the normalized step names used in time.txt.

    Assumption used here:
    - MarkDuplicates is always GATK MarkDuplicates.
    """
    return {
        "rnaseq": {
            "MarkDuplicates": 2.0,
            "SplitNCigarReads": 1.0,
            "BaseRecalibrator": 1.0,
            "ApplyBQSR": 1.0,
            "HaploTypeCaller": 6.0,
            "VariantFiltration": 1.0,
        },
        "exomeseq": {
            "MarkDuplicates": 2.0,
            "BaseRecalibrator": 1.0,
            "ApplyBQSR": 1.0,
            "HaploTypeCaller": 7.0,   # includes GenotypeGVCFs time in this log block
            "VariantFiltration": 1.0,
        },
        "wgs": {
            "MarkDuplicates": 2.0,
            "BaseRecalibrator": 1.0,
            "ApplyBQSR": 1.0,
            "HaploTypeCaller": 7.0,   # includes GenotypeGVCFs time in this log block
            "VariantFiltration": 1.0,
        },
    }

def normalize_method(method: str) -> str:
    """
    Normalize method name to one of: rnaseq, exomeseq, wgs
    """
    m = method.strip().lower()
    if "rna" in m:
        return "rnaseq"
    if "exome" in m:
        return "exomeseq"
    if "wgs" in m:
        return "wgs"
    raise ValueError(f"Unknown method: {method}")


def parse_time_file(path_to_time: str | Path) -> Dict[str, float]:
    """
    Parse a time.txt file and return step durations in hours.

    Only steps that have both a Start and Finished entry in the log are included.
    The 'Checking for read groups...' line is intentionally ignored because it has
    no matching finish timestamp in the current logs.
    """
    path = Path(path_to_time)
    if not path.exists():
        raise FileNotFoundError(f"time.txt not found: {path}")

    step_alias = {
        "Start marking duplicates": ("start", "MarkDuplicates"),
        "Finished Marked Duplicates": ("end", "MarkDuplicates"),
        "Start SplitNCigarReads": ("start", "SplitNCigarReads"),
        "Finished SplitNCigarReads": ("end", "SplitNCigarReads"),
        "Start BaseRecalibrator": ("start", "BaseRecalibrator"),
        "Finished BaseRecalibrator": ("end", "BaseRecalibrator"),
        "Start ApplyBQSR": ("start", "ApplyBQSR"),
        "Finished ApplyBQSR": ("end", "ApplyBQSR"),
        "Start HaploTypeCaller": ("start", "HaploTypeCaller"),
        "Finished HaploTypeCaller": ("end", "HaploTypeCaller"),
        "Start VariantFiltration": ("start", "VariantFiltration"),
        "Finished VariantFiltration": ("end", "VariantFiltration"),
        "Start GATK": ("start_pipeline", "Pipeline"),
        "Finished pipeline": ("end_pipeline", "Pipeline"),
    }

    starts: Dict[str, datetime] = {}
    ends: Dict[str, datetime] = {}
    pipeline_start: Optional[datetime] = None
    pipeline_end: Optional[datetime] = None

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue

            ts = datetime.strptime(line[:17], TIME_FORMAT)
            msg = line[18:].strip()

            if msg not in step_alias:
                continue

            event_type, step_name = step_alias[msg]

            if event_type == "start":
                starts[step_name] = ts
            elif event_type == "end":
                ends[step_name] = ts
            elif event_type == "start_pipeline":
                pipeline_start = ts
            elif event_type == "end_pipeline":
                pipeline_end = ts

    durations_h: Dict[str, float] = {}
    for step_name, start_ts in starts.items():
        end_ts = ends.get(step_name)
        if end_ts is not None and end_ts >= start_ts:
            durations_h[step_name] = (end_ts - start_ts).total_seconds() / 3600.0

    if pipeline_start is not None and pipeline_end is not None and pipeline_end >= pipeline_start:
        durations_h["PipelineWallTime"] = (pipeline_end - pipeline_start).total_seconds() / 3600.0

    return durations_h


def calculate_cpu_hours_for_one_sample(
    sample: str,
    method: str,
    base_dir: str | Path = "results",
    cpu_map: Optional[Dict[str, Dict[str, float]]] = None,
) -> Dict[str, float | str]:
    """
    Calculate per-step and total CPU hours for one sample/method.

    Returns one flat dict, suitable for appending into a DataFrame row.
    """
    cpu_map = cpu_map or get_default_cpu_map()
    method_key = normalize_method(method)
    step_cpu_map = cpu_map[method_key]

    path_to_time = Path(base_dir) / f"{sample}_{method}" / "GATK" /"time.txt"
    print (path_to_time)
    step_hours = parse_time_file(path_to_time)

    row: Dict[str, float | str] = {
        "sample": sample,
        "method": method,
        "pathToTime": str(path_to_time),
        "wall_hours": float(step_hours.get("PipelineWallTime", 0.0)),
    }

    total_cpu_hours = 0.0
    for step_name, estimated_cpus in step_cpu_map.items():
        wall_h = float(step_hours.get(step_name, 0.0))
        cpu_h = wall_h * estimated_cpus
        row[f"{step_name}_wall_h"] = wall_h
        row[f"{step_name}_cpu_h"] = cpu_h
        total_cpu_hours += cpu_h

    row["total_cpu_hours"] = total_cpu_hours
    return row


def build_cpu_hours_df(
    datasets: Iterable[str],
    methods: Iterable[str],
    base_dir: str | Path = "results",
    cpu_map: Optional[Dict[str, Dict[str, float]]] = None,
    skip_missing: bool = True,
) -> pd.DataFrame:
    """
    Loop over all samples and methods and return a DataFrame with CPU-hour estimates.

    Usage
    -----
    df = build_cpu_hours_df(datasets, methods)

    This uses the same pattern you requested:
        for sample in tqdm.tqdm(datasets):
            for method in methods:
                pathToTime = f"results/{sample}_{method}/time.txt"
    """
    rows: List[Dict[str, float | str]] = []

    for sample in tqdm.tqdm(datasets):
        for method in methods:
            try:
                row = calculate_cpu_hours_for_one_sample(
                    sample=sample,
                    method=method,
                    base_dir=base_dir,
                    cpu_map=cpu_map,
                )
                rows.append(row)
            except FileNotFoundError:
                if not skip_missing:
                    raise
            except Exception:
                if not skip_missing:
                    raise

    df = pd.DataFrame(rows)

    if not df.empty:
        sort_cols = [c for c in ["method", "sample"] if c in df.columns]
        df = df.sort_values(sort_cols).reset_index(drop=True)

    return df


def summarize_cpu_hours_by_method(df: pd.DataFrame) -> pd.DataFrame:
    """
    Summarize CPU-hour estimates by method.
    """
    if df.empty:
        return pd.DataFrame(
            columns=[
                "method",
                "n_samples",
                "mean_wall_hours",
                "median_wall_hours",
                "mean_cpu_hours",
                "median_cpu_hours",
                "total_cpu_hours",
            ]
        )

    summary = (
        df.groupby("method", dropna=False)
        .agg(
            n_samples=("sample", "nunique"),
            mean_wall_hours=("wall_hours", "mean"),
            median_wall_hours=("wall_hours", "median"),
            mean_cpu_hours=("total_cpu_hours", "mean"),
            median_cpu_hours=("total_cpu_hours", "median"),
            total_cpu_hours=("total_cpu_hours", "sum"),
        )
        .reset_index()
    )

    return summary


def export_cpu_hours_dataframes(
    datasets: Iterable[str],
    methods: Iterable[str],
    base_dir: str | Path = "results",
    cpu_map: Optional[Dict[str, Dict[str, float]]] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Convenience wrapper returning:
    1. step-level CPU estimate table
    2. per-sample per-method CPU-hours DataFrame
    3. per-method summary DataFrame
    """
    cpu_table = get_cpu_estimate_table()
    df = build_cpu_hours_df(
        datasets=datasets,
        methods=methods,
        base_dir=base_dir,
        cpu_map=cpu_map,
    )
    summary_df = summarize_cpu_hours_by_method(df)
    return cpu_table, df, summary_df

# 1. Get CPU-per-step estimation table
cpu_table = get_cpu_estimate_table()
print(cpu_table)

# 2. Build per-sample CPU hours DataFrame
df = build_cpu_hours_df(
    datasets=datasets,
    methods=methods,
    base_dir="results"
)

print(df.head())

# 3. Summarize by method
summary_df = summarize_cpu_hours_by_method(df)
print(summary_df)

# 4. (Optional) Run everything in one call
cpu_table, df, summary_df = export_cpu_hours_dataframes(
    datasets=datasets,
    methods=methods,
    base_dir="results"
)

# 5. Save outputs
cpu_table.to_csv("cpu_step_estimates.csv", index=False)
df.to_csv("cpu_hours_per_sample.csv", index=False)
summary_df.to_csv("cpu_hours_summary.csv", index=False)

#%% memory BAM

from __future__ import annotations

from pathlib import Path
from typing import Iterable, List, Dict, Tuple, Optional

import pandas as pd
import tqdm


def get_bam_path(sample: str, method: str, data_dir: str | Path = "data") -> Path:
    """
    Return the BAM path for one sample/method pair.

    Expected layout:
    - RNAseq:   data/{sample}_{method}/STARaligner/Aligned_sorted.out.bam
    - other:    data/{sample}_{method}/bwa/Aligned_sorted.bam
    """
    path_to_dataset = Path(data_dir) / f"{sample}_{method}"

    if method == "RNAseq":
        return path_to_dataset / "STARaligner" / "Aligned_sorted.out.bam"
    return path_to_dataset / "bwa" / "Aligned_sorted.bam"


def bytes_to_gb(size_in_bytes: int, binary: bool = False) -> float:
    """
    Convert bytes to GB.

    Parameters
    ----------
    size_in_bytes : int
        File size in bytes.
    binary : bool
        If False, use decimal GB = 1e9 bytes.
        If True, use binary GiB = 1024^3 bytes.
    """
    divisor = 1024**3 if binary else 10**9
    return size_in_bytes / divisor


def get_bam_size_for_one_sample(
    sample: str,
    method: str,
    data_dir: str | Path = "data",
    binary: bool = False,
) -> Dict[str, float | str | bool]:
    """
    Return BAM size information for one sample/method pair.
    """
    path_to_bam = get_bam_path(sample=sample, method=method, data_dir=data_dir)

    row: Dict[str, float | str | bool] = {
        "sample": sample,
        "method": method,
        "pathToBam": str(path_to_bam),
        "bam_exists": path_to_bam.exists(),
    }

    if path_to_bam.exists():
        size_bytes = path_to_bam.stat().st_size
        row["bam_size_bytes"] = int(size_bytes)
        row["bam_size_gb"] = float(bytes_to_gb(size_bytes, binary=binary))
    else:
        row["bam_size_bytes"] = pd.NA
        row["bam_size_gb"] = pd.NA

    return row


def build_bam_size_df(
    datasets: Iterable[str],
    methods: Iterable[str],
    data_dir: str | Path = "data",
    binary: bool = False,
    skip_missing: bool = False,
) -> pd.DataFrame:
    """
    Build a DataFrame with BAM sizes for all sample/method pairs.

    Uses the same setup:
        for sample in datasets:
            for method in methods:
                pathToDataset = f"data/{sample}_{method}"
                if method == "RNAseq":
                    pathToBam = f"{pathToDataset}/STARaligner/Aligned_sorted.out.bam"
                else:
                    pathToBam = f"{pathToDataset}/bwa/Aligned_sorted.bam"
    """
    rows: List[Dict[str, float | str | bool]] = []

    for sample in tqdm.tqdm(datasets):
        for method in methods:
            row = get_bam_size_for_one_sample(
                sample=sample,
                method=method,
                data_dir=data_dir,
                binary=binary,
            )

            if skip_missing and not row["bam_exists"]:
                continue

            rows.append(row)

    df = pd.DataFrame(rows)

    if not df.empty:
        df = df.sort_values(["method", "sample"]).reset_index(drop=True)

    return df


def summarize_bam_sizes_by_method(df_bam: pd.DataFrame) -> pd.DataFrame:
    """
    Summarize BAM sizes by method.
    """
    if df_bam.empty:
        return pd.DataFrame(
            columns=[
                "method",
                "n_rows",
                "n_found",
                "mean_bam_size_gb",
                "median_bam_size_gb",
                "min_bam_size_gb",
                "max_bam_size_gb",
                "total_bam_size_gb",
            ]
        )

    df2 = df_bam.copy()
    df2["bam_size_gb"] = pd.to_numeric(df2["bam_size_gb"], errors="coerce")

    summary = (
        df2.groupby("method", dropna=False)
        .agg(
            n_rows=("sample", "size"),
            n_found=("bam_exists", "sum"),
            mean_bam_size_gb=("bam_size_gb", "mean"),
            median_bam_size_gb=("bam_size_gb", "median"),
            min_bam_size_gb=("bam_size_gb", "min"),
            max_bam_size_gb=("bam_size_gb", "max"),
            total_bam_size_gb=("bam_size_gb", "sum"),
        )
        .reset_index()
    )

    return summary



rows = []

for sample in tqdm.tqdm(datasets):
    for method in methods:
        pathToDataset = f"data/{sample}_{method}"

        if method == "RNAseq":
            pathToBam = f"{pathToDataset}/STARaligner/Aligned_sorted.out.bam"
        else:
            pathToBam = f"{pathToDataset}/bwa/Aligned_sorted.bam"

        bam_path = Path(pathToBam)

        rows.append({
            "sample": sample,
            "method": method,
            "pathToBam": pathToBam,
            "bam_exists": bam_path.exists(),
            "bam_size_gb": bam_path.stat().st_size / 1e9 if bam_path.exists() else pd.NA,
        })

df_bam = pd.DataFrame(rows)

# optional summary
bam_summary_df = (
    df_bam.groupby("method")
    .agg(
        n_samples=("sample", "nunique"),
        n_found=("bam_exists", "sum"),
        mean_bam_size_gb=("bam_size_gb", "mean"),
        median_bam_size_gb=("bam_size_gb", "median"),
        total_bam_size_gb=("bam_size_gb", "sum"),
    )
    .reset_index()
)

print(df_bam.head())
print(bam_summary_df)

#%%
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd


base_colors = {
    'WGS': '#6D91CB',
    'exomeSeq': '#F37B8F',
    'RNAseq': '#1BB1AA',
}


def lighten_color(color, amount=0.35):
    """
    Lighten a color by mixing it with white.
    amount=0 -> original color
    amount=1 -> white
    """
    rgb = np.array(mcolors.to_rgb(color))
    white = np.array([1, 1, 1])
    return mcolors.to_hex(rgb + (white - rgb) * amount)


def plot_bar_jitter(
    df,
    value_col,
    ylabel,
    title,
    base_colors,
    method_order=("WGS", "exomeSeq", "RNAseq"),
    jitter_width=0.12,
    bar_width=0.5,
    dot_size=50,
    alpha_dots=0.9,
    alpha_bars=1.0,
    figsize=(4, 5),
):
    """
    Bar = mean per method
    Dots = actual sample values jittered on top
    """
    df_plot = df.copy()
    df_plot = df_plot[df_plot["method"].isin(method_order)].copy()
    df_plot[value_col] = pd.to_numeric(df_plot[value_col], errors="coerce")
    df_plot = df_plot.dropna(subset=[value_col])

    means = (
        df_plot.groupby("method")[value_col]
        .mean()
        .reindex(method_order)
    )
    print (means)
    fig, ax = plt.subplots(figsize=figsize)

    x = np.arange(len(method_order))

    # bars
    bar_colors = [lighten_color(base_colors[m], amount=0.35) for m in method_order]
    ax.bar(
        x,
        means.values,
        width=bar_width,
        color=bar_colors,
        alpha=alpha_bars,
        zorder=1,
    )

    # jittered dots
    rng = np.random.default_rng(42)
    for i, method in enumerate(method_order):
        vals = df_plot.loc[df_plot["method"] == method, value_col].values
        if len(vals) == 0:
            continue

        jitter = rng.uniform(-jitter_width, jitter_width, size=len(vals))
        ax.scatter(
            np.full(len(vals), x[i]) + jitter,
            vals,
            s=dot_size,
            color=base_colors[method],
            edgecolor = "white",
            alpha=alpha_dots,
            zorder=2,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(method_order)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    plt.rcParams["svg.fonttype"] = "none"
    plt.savefig(f"results/plots/{title}.svg", bbox_inches = 'tight')
    return fig, ax


# --- CPU hours plot ---
fig1, ax1 = plot_bar_jitter(
    df=df,
    value_col="total_cpu_hours",
    ylabel="CPU hours",
    title="FigS1B",
    base_colors=base_colors,
)

# --- BAM size plot ---
fig2, ax2 = plot_bar_jitter(
    df=df_bam,
    value_col="bam_size_gb",
    ylabel="BAM size (GB)",
    title="FigS1C",
    base_colors=base_colors,
)

plt.show()