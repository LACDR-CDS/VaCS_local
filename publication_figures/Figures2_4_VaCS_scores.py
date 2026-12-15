#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Nov 18 15:55:40 2025

@author: rafaella
"""


from collections import defaultdict
import pickle
import tqdm
import pandas as pd
import numpy as np
import os
from random import sample
import subprocess
from pathlib import Path
import seaborn as sns

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib_venn import venn2
from matplotlib.lines import Line2D

from utils.annotationFunctions import  createGTFdict
from utils.variantScoring import score_small
from utils.publication_figures_utils import plot_risk_score_distribution_multiplemethods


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
    
### Read annotation files
#Get dictionary with all annotations from the gtf file;
try:
    with open('data/resources/gtfDictNCBI_new.pickle', 'rb') as handle:
        gtfDict = pickle.load(handle)
except FileNotFoundError: #if the file hasn't been generated yet
    print ('GTF dictionary not found. Generating it..')
    #Read gtf file
    gtfFile = "data/resources/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf"
    #Create a dictionary of all genes 
    gtfDict = createGTFdict (gtfFile)
    with open('data/resources/gtfDictNCBI_new.pickle', 'wb') as handle:
        pickle.dump({k:v for k, v in gtfDict.items()}, handle)
    


#%% Load all variants in a dictionary
dfs = defaultdict(lambda: defaultdict(lambda: defaultdict()))

#use as: dfs['donor1']['exomeSeq']
annotation_cols = ["LOCATION", "EXONorINTRON",  'GENEPRODUCT', 'GENEINFO']

for key in tqdm.tqdm(datasets):
    #Create identifiers for position: CHROM_POS_REF, and variant: CHROM_POS_REF_ALT
    for method in methods:
        df_name = f'{key}_{method}'
        if os.path.exists(f'results/{df_name}'):
            #All variants
            df = pd.read_csv(os.path.join ('results', df_name, 'allAnnotated.csv'), index_col=0)
            
            if 'GATK' in df.columns:
                df = df[df.GATK == 1] #keep only GATK
            df['identifier_position'] = df['CHROM'].astype(str) + '-' + df['POS'].astype(str) + '-' + df['REF']
            df['identifier_variant'] = df['CHROM'].astype(str) + '-' + df['POS'].astype(str) + '-' + df['REF'] + '-' + df['ALT']
            #Remove duplicated variant entries 
            ident = pd.DataFrame(df).drop_duplicates(subset='identifier_variant', keep="first").reset_index(drop=True)
            dfs[key][df_name.split('_')[-1]] = ident
    
for key in tqdm.tqdm(dfs.keys()):
    for key2 in methods:
        dfs[key][key2] = dfs[key][key2][dfs[key][key2]['DP_GATK'] >=10]


#%% Plot risk distributions and concat all variant info

variants_scored = defaultdict(lambda: defaultdict())
methods = ['WGS', 'exomeSeq', 'RNAseq']

risk_all = {m: [] for m in methods}   # method -> list of arrays


for key in tqdm.tqdm(datasets):
    for method in methods:
        v = pd.read_csv(f'results/{key}_{method}/report/all_variants_scored.csv.gz', compression = 'gzip') 
        #v = pd.read_csv(f'results/{key}_{method}/scored_variants_smallscore.csv.gz', compression = 'gzip') 
        #Specify key and method
        v['sample'] = key
        v['method'] = method
        
        #concat
        variants_scored[key][method] = v
        risk_all[method].append( variants_scored[key][method]['normalized_final_score'].dropna().values)

risk_all_concat = {m: np.concatenate(risk_all[m]) if len(risk_all[m]) else np.array([]) for m in methods}
plot_risk_score_distribution_multiplemethods(risk_all_concat, methods, 'Fig2C')


## concat all variant info

all_variants = pd.concat([
    v
    for sample_dict in variants_scored.values()
    for v in sample_dict.values()
], ignore_index=True)

all_variants.to_csv('risk_vars.csv.gz', compression = 'gzip')


#%% extract gene expression for every  sample/gene

samples = defaultdict()
for key in datasets:
    count_matrix = pd.read_csv(f'data/{key}_RNAseq/countMatrix.csv')
    count_matrix = count_matrix.rename(columns={count_matrix.columns[0]:'gene',
                                                count_matrix.columns[1]:'counts'})
    samples[key] = count_matrix


def counts_to_log2cpm(df, gene_col="gene", count_col="counts" ):
    """
    df: columns [gene, counts] (counts can be int/float)
    """
    # coerce
    df = df[[gene_col, count_col]].copy()
    df[count_col] = pd.to_numeric(df[count_col], errors="coerce").fillna(0)

    # if genes repeat, collapse
    df = df.groupby(gene_col, as_index=False)[count_col].sum()

    lib_size = df[count_col].sum()
    if lib_size == 0:
        # all zeros; return zeros in log2cpm
        df["log2cpm"] = 0.0
        return df[[gene_col, "log2cpm"]]

    cpm = (df[count_col] / lib_size) * 1e6
    df["log2cpm"] = np.log2(cpm + 1)

    return df[[gene_col, "log2cpm"]]


# --- Build per-sample log2cpm columns ---
sample_tables = []

for key in datasets:
    cm = pd.read_csv(f"data/{key}_RNAseq/countMatrix.csv")

    # standardize column names: first col gene, second col counts
    cm = cm.rename(columns={cm.columns[0]: "gene", cm.columns[1]: "counts"})

    # process to log2cpm
    log_tbl = counts_to_log2cpm(cm, gene_col="gene", count_col="counts")

    # rename value column to the sample key
    log_tbl = log_tbl.rename(columns={"log2cpm": key})

    sample_tables.append(log_tbl)

# Outer-merge all samples by gene
merged = sample_tables[0]
for tbl in sample_tables[1:]:
    merged = merged.merge(tbl, on="gene", how="outer")

sample_cols = list(datasets)


# Reorder: gene, avg, sd, then per-sample columns
merged = merged[["gene"] + sample_cols]


#%% show all captured variants by risk and expression

all_variants= pd.read_csv('risk_vars.csv.gz', compression = 'gzip', index_col= 0)


high_risk = all_variants[
    all_variants["normalized_final_score"] >= 0.4
].copy()

# Aggregate per sample and variant 
agg = (
    high_risk
    .groupby(["sample", "identifier_variant"], as_index=False)
    .agg({
        "normalized_final_score": "max",
        "GENEINFO_resolved": "first",
        "method": lambda x: set(x)
    })
    .rename(columns={
        "identifier_variant": "variant",
        "normalized_final_score": "risk_score",
        "GENEINFO_resolved": "gene"
    })
)

# Classify sequencing method overlap
def classify_method(methods):
    has_rna = "RNAseq" in methods
    has_exome = "exomeSeq" in methods
    has_wgs = "WGS" in methods

    if has_rna and has_exome:
        label = "Both methods"
    elif has_rna:
        label = "RNAseq only"
    elif has_exome:
        label = "ExomeSeq only"
    else:
        label = "Neither method"

    return pd.Series({
        "method_group": label,
        "has_wgs": has_wgs
    })

agg[["method_group", "has_wgs"]] = agg["method"].apply(classify_method)

#  Assign VaCS bins
agg["risk_bin"] = pd.cut(
    agg["risk_score"],
    bins=[0.4, 0.5, 0.6, np.inf],
    labels=["0.4-0.5", "0.5-0.6", ">=0.6"],
    right=False
)

plot_df = agg.dropna(subset=["risk_bin", "gene"])

#  Convert expression matrix to long format 
expr_long = merged.melt(
    id_vars="gene",
    var_name="sample",
    value_name="expression"
)

# Match expression by gene and sample 
plot_df = plot_df.merge(
    expr_long,
    on=["gene", "sample"],
    how="left"
)

risk_bin_order = ["0.4-0.5", "0.5-0.6", ">=0.6"]


style_map = {
    "Both methods": {
        "marker": "o",
        "color": "#9BE39B",
        "label": "WGS + WES + RNAseq"
    },
    "ExomeSeq only": {
        "marker": "s",
        "color": "#F37B8F",
        "label": "WES only"
    },
    "RNAseq only": {
        "marker": "^",
        "color": "#1BB1AA",
        "label": "RNAseq only"
    },
    "Neither method": {
        "marker": "X",
        "color": "#FCD151",
        "label": "WGS only"
    }
}

plt.figure(figsize=(6, 5))

# Wider spacing between first/second bins, less extra space after last
x_pos = {
    "0.4-0.5": 0.0,
    "0.5-0.6": 1.2,
    ">=0.6": 2.2
}

plt.rcParams.update({
    "font.size": 16,
    "axes.titlesize": 16,
    "axes.labelsize": 16,
    "xtick.labelsize": 16,
    "ytick.labelsize": 16,
    "legend.fontsize": 16,
    "legend.title_fontsize": 16
})

ax = plt.gca()

rng = np.random.default_rng(1)

method_offsets = {
    "ExomeSeq only": -0.24,
    "RNAseq only": -0.02,
    "Both methods": 0.12,
    "Neither method": 0.3
}

for method_group, style in style_map.items():
    sub = plot_df[plot_df["method_group"].eq(method_group)].copy()

    if sub.empty:
        continue

    x = sub["risk_bin"].map(x_pos).astype(float).to_numpy()

    # manual dodge + small jitter
    x = (
        x
        + method_offsets[method_group]
        + rng.uniform(-0.04, 0.04, size=len(sub))
    )

    edgecolors = np.where(sub["has_wgs"], "black", "red")
    linewidths = np.where(sub["has_wgs"], 1.0, 1.2)

    ax.scatter(
        x,
        sub["expression"],
        marker=style["marker"],
        s=90,
        c=style["color"],
        edgecolors=edgecolors,
        linewidths=linewidths,
        alpha=0.8,
        label=style["label"]
    )
ax.set_xticks([x_pos[x] for x in risk_bin_order])
ax.set_xticklabels(risk_bin_order)

ax.set_xlim(-0.45, 2.65)

method_handles = [
    Line2D(
        [0], [0],
        marker=style["marker"],
        color="none",
        markerfacecolor=style["color"],
        markeredgecolor="black",
        markeredgewidth=1,
        markersize=10,
        linestyle="None",
        label=style["label"]
    )
    for style in style_map.values()
]

no_wgs_handle = Line2D(
    [0], [0],
    marker="o",
    color="none",
    markerfacecolor="white",
    markeredgecolor="red",
    markeredgewidth=1.5,
    markersize=10,
    linestyle="None",
    label="Not detected by WGS"
)

handles = method_handles + [no_wgs_handle]

ax.legend(
    handles=handles,
    title="Variant captured by:",
    bbox_to_anchor=(1.02, 0.5),
    loc="center left"
)

ax.set_ylabel("Gene expression (log2(CPM+1))")
ax.set_xlabel("VaCS")

plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/Fig2F.svg", bbox_inches="tight")
plt.show()


#%% captured vars by expression between methods 

# ---------------------------------
# 1. Keep only what is needed
# ---------------------------------
#all_variants= pd.read_csv('risk_vars.csv.gz', compression = 'gzip', index_col= 0)
all_variants= pd.read_csv('results/risk.csv.gz', compression = 'gzip', index_col= 0)

# optional but often helps memory
all_variants['sample'] = all_variants['sample'].astype('category')
all_variants['method'] = all_variants['method'].astype('category')

# ---------------------------------
# 2. Remove rows without gene
# ---------------------------------
all_variants = all_variants[all_variants['GENEINFO_resolved'].notna()].copy()

# ---------------------------------
# 3. Keep one row per sample + variant + method
#    This is much cheaper than a groupby
# ---------------------------------
all_variants = all_variants.drop_duplicates(subset=['sample', 'identifier_variant', 'method'])

# ---------------------------------
# 4. Build a fast expression lookup
#    key = (gene, sample) -> expression
# ---------------------------------
expr_lookup = (
    merged.set_index('gene')
    .stack()
    .to_dict()
)

# ---------------------------------
# 5. Map expression without merge
# ---------------------------------
all_variants['expression'] = [
    expr_lookup.get((g, s), np.nan)
    for g, s in zip(all_variants['gene'], all_variants['sample'])
]



all_variants['expression'] = [
    expr_lookup.get((g, s), np.nan)
    for g, s in zip(
        all_variants['GENEINFO_resolved'],
        all_variants['sample']
    )
]


plot_order = ['WGS', 'exomeSeq', 'RNAseq']
palette = {
    'WGS': '#6D91CB',
    'exomeSeq': '#F37B8F',
    'RNAseq': '#1BB1AA'
}

# ---------------------------------
# 6. Optional: subsample for plotting speed
#    Violin shape will look the same with enough points
# ---------------------------------
#max_per_method = 100000

# df_plot = (
#     all_variants.groupby('method', group_keys=False)
#       .apply(lambda x: x.sample(min(len(x), max_per_method), random_state=12))
#       .copy()
# )

df_plot = all_variants

# ---------------------------------
# 7. Plot
# ---------------------------------
plt.figure(figsize=(7, 5))

plt.rcParams.update({
    'font.size': 16,
    'axes.titlesize': 16,
    'axes.labelsize': 16,
    'xtick.labelsize': 16,
    'ytick.labelsize': 16
})

sns.violinplot(
    data=df_plot,
    x='method',
    y='expression',
    order=plot_order,
    palette=palette,
    inner='box',
    cut=0
)


plt.ylabel('Gene expression (log2(CPM + 1))\n of intragenic variant')
plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/Fig2E.svg", bbox_inches = 'tight')
plt.tight_layout()
plt.show()

#%% how many more expressed vars

df = df_plot.copy()

df['expr_gt_0'] = df['expression'] > 0
df['expr_gt_1'] = df['expression'] > 1

counts = (
    df.groupby(['sample', 'method'])
    .agg(
        n_expr_gt_0=('expr_gt_0', 'sum'),
        n_expr_gt_1=('expr_gt_1', 'sum')
    )
    .reset_index()
)

counts_wide = counts.pivot(
    index='sample',
    columns='method',
    values=['n_expr_gt_0', 'n_expr_gt_1']
).fillna(0)



counts_wide = counts_wide.reset_index()

# flatten column names
counts_wide.columns = [
    f"{metric}_{method}"
    for metric, method in counts_wide.columns
]

#compute >0
mean_RNA_gt0 = counts_wide['n_expr_gt_0_RNAseq'].mean()
mean_exome_gt0 = counts_wide['n_expr_gt_0_exomeSeq'].mean()
mean_WGS_gt0 = counts_wide['n_expr_gt_0_WGS'].mean()

mean_RNA_gt1 = counts_wide['n_expr_gt_1_RNAseq'].mean()
mean_exome_gt1 = counts_wide['n_expr_gt_1_exomeSeq'].mean()
mean_WGS_gt1 = counts_wide['n_expr_gt_1_WGS'].mean()

fc_RNA_vs_exome_gt0 = mean_RNA_gt0 / mean_exome_gt0
fc_RNA_vs_WGS_gt0 = mean_RNA_gt0 / mean_WGS_gt0

fc_RNA_vs_exome_gt1 = mean_RNA_gt1 / mean_exome_gt1
fc_RNA_vs_WGS_gt1 = mean_RNA_gt1 / mean_WGS_gt1

results = {
    'gt0': {
        'RNAseq_mean': mean_RNA_gt0,
        'exomeSeq_mean': mean_exome_gt0,
        'WGS_mean': mean_WGS_gt0,
        'RNA_vs_exome_fold': fc_RNA_vs_exome_gt0,
        'RNA_vs_WGS_fold': fc_RNA_vs_WGS_gt0
    },
    'gt1': {
        'RNAseq_mean': mean_RNA_gt1,
        'exomeSeq_mean': mean_exome_gt1,
        'WGS_mean': mean_WGS_gt1,
        'RNA_vs_exome_fold': fc_RNA_vs_exome_gt1,
        'RNA_vs_WGS_fold': fc_RNA_vs_WGS_gt1
    }
}

# -------------------------
# Convert fold → % increase
# -------------------------
pct_vs_exome_gt0 = (
    (results['gt0']['RNAseq_mean'] - results['gt0']['exomeSeq_mean'])
    / results['gt0']['exomeSeq_mean']
) * 100

pct_vs_WGS_gt0 = (
    (results['gt0']['RNAseq_mean'] - results['gt0']['WGS_mean'])
    / results['gt0']['WGS_mean']
) * 100
pct_vs_exome_gt1= (
    (results['gt1']['RNAseq_mean'] - results['gt1']['exomeSeq_mean'])
    / results['gt1']['exomeSeq_mean']
) * 100

pct_vs_WGS_gt1 = (
    (results['gt1']['RNAseq_mean'] - results['gt1']['WGS_mean'])
    / results['gt1']['WGS_mean']
) * 100


# with open("percentage_increase_summary.txt", "w") as f:
#     f.write("Percentage increase of RNAseq vs exomeSeq and WGS\n")
#     f.write("=================================================\n\n")

#     f.write("gt0\n")
#     f.write("----\n")
#     f.write(f"RNAseq vs exomeSeq: {pct_vs_exome_gt0:.2f}%\n")
#     f.write(f"RNAseq vs WGS: {pct_vs_WGS_gt0:.2f}%\n\n")

#     f.write("gt1\n")
#     f.write("----\n")
#     f.write(f"RNAseq vs exomeSeq: {pct_vs_exome_gt1:.2f}%\n")
#     f.write(f"RNAseq vs WGS: {pct_vs_WGS_gt1:.2f}%\n")


with open("percentage_increase_summary.txt", "w") as f:

    f.write("Percentage increase of RNAseq vs exomeSeq and WGS\n")
    f.write("=================================================\n\n")

    for threshold in ['gt_0', 'gt_1']:

        f.write(f"Expression {threshold.replace('gt_', '> ')}\n")
        f.write("--------------------------------\n")

        rna = counts_wide[f'n_expr_{threshold}_RNAseq']

        for method in ['exomeSeq', 'WGS']:

            comparator = counts_wide[
                f'n_expr_{threshold}_{method}'
            ].replace(0, np.nan)

            # Percentage increase per dataset
            pct = ((rna - comparator) / comparator) * 100

            # Mean and SD across datasets
            mean_pct = pct.mean()
            sd_pct = pct.std(ddof=1)
            n = pct.count()

            line = (
                f"RNAseq vs {method}: "
                f"{mean_pct:.2f} ± {sd_pct:.2f}% "
                f"(mean ± SD, n={n})"
            )

            print(line)
            f.write(line + "\n")

        f.write("\n")



#%% pareto mutational distribution genes

#all_variants= pd.read_csv('risk_vars.csv.gz', compression = 'gzip', index_col= 0)
high_risk_rnaseq = all_variants[(all_variants.method == 'RNAseq')  & (all_variants.risk_score >=0.4)]

# Mutation counts per gene
gene_counts = (
    high_risk_rnaseq
    .dropna(subset=["GENEINFO_resolved"])
    .drop_duplicates(subset=[
        "sample", "identifier_variant", "GENEINFO_resolved"
    ])
    .groupby("GENEINFO_resolved")
    .size()
    .sort_values(ascending=False)
)

gene_counts.index.name = "gene"

# Optional: keep only genes with >1 event
#gene_counts = gene_counts[gene_counts > 1]

# Pareto table
pareto = pd.DataFrame({
    "gene": gene_counts.index,
    "count": gene_counts.values
})

pareto["cum_pct"] = (
    pareto["count"].cumsum()
    / pareto["count"].sum()
    * 100
)


pareto = pareto[pareto['count'] > 1]

# Plot
fig, ax1 = plt.subplots(figsize=(8, 5))

# Bars = mutation counts
bars = ax1.bar(
    range(len(pareto)),
    pareto["count"],
    alpha=0.8,
    color = '#7E76B7'
)

ax1.set_ylabel("Mutation events")
ax1.set_xlabel("Genes ranked by mutation frequency")
ax1.set_xticks([])

# Cumulative percentage line
ax2 = ax1.twinx()

ax2.plot(
    range(len(pareto)),
    pareto["cum_pct"],
    marker="o",
    linewidth=1.5,
    color = '#3E386B'
)

ax2.set_ylabel("Cumulative percentage of mutation events")
ax2.set_ylim(0, 105)

for i in range(len(pareto)):
    ax1.text(
        i,
        0.2,
        pareto.loc[i, "gene"],
        rotation=90,
        ha="center",
        va="bottom",
        fontsize=10
    )


# Clean up
ax1.spines["top"].set_visible(False)
ax2.spines["top"].set_visible(False)


plt.tight_layout()

plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/Fig4B.svg", bbox_inches="tight")
plt.show()


#%% overlap with nissim genes

nissim_genes_fig1d = set(['TP53', 'ERBB2', 'SMO', 'NOTCH1', 'ATM', 'FGFR3', 'ATR', 
                      'CREBBP', 'PMS2', 'ERCC4', 'NOTCH2', 'ASXL1', 'FGFR2', 
                      'TET2', 'PPP2R1A', 'MET', 'FAT1'])

our_genes_04 = set(['MET', 'TERT', 'COL1A1', 'PREX2', 'RAD50', 'TRRAP', 'BCOR', 'FAT1', 
                'CDH1', 'SDHB', 'MYC', 'DHCR7', 'KMT2C', 'APC', 'CLIP1', 'ANK1',
                'TP53', 'VHL', 'NOTCH2', 'BRCA2', 'CCNB1IP1', 'ERCC4', 'ELK4', 'SDHD',
                'ERCC2', 'GMPS', 'TCF3', 'NCOR1', 'POLQ', 'CHEK2', 'EWSR1', 'TRIP11', 
                'NF1', 'BRIP1', 'PTPN11', 'RPN1', 'NOTCH1', 'TRAF7', 'TSC1', 'BMPR1A', 
                'WRN', 'POLG', 'MYO5A', 'ARID2', 'AKT1', 'MLH1', 'CANT1', 'CTNND2',
                'USP8', 'PTCH1', 'PALB2', 'NBN', 'STK11', 'KMT2A', 'KNL1', 'ATR', 
                'SALL4', 'ERCC5', 'KAT7', 'ATM', 'POLE', 'MAP3K1', 'RET', 'KDR', 
                'AKAP9', 'POLD1'])


plt.figure(figsize=(6, 6))

v = venn2(
    [nissim_genes_fig1d, our_genes_04],
    set_labels=("Genes mutated in iPSCs\nfrom Lezmi. et al, 2023", "Genes with variants\nof risk score >=0.4")
)
common_genes = sorted(nissim_genes_fig1d &  our_genes_04)

# Colors
yellow = "#F2C530"
purple = "#7E76B7"
overlap = "#D1682C"   # muted yellow-purple blend

colors = {
    "10": yellow,
    "01": purple,
    "11": overlap
}

# Apply colors + white borders
for region_id, color in colors.items():
    patch = v.get_patch_by_id(region_id)
    if patch is not None:
        patch.set_color(color)
        patch.set_alpha(0.85)
        patch.set_edgecolor("white")
        patch.set_linewidth(1)

# Style labels
for text in v.set_labels:
    if text is not None:
        text.set_fontsize(11)

for text in v.subset_labels:
    if text is not None:
        text.set_fontsize(12)

# Add common genes below
common_text = "Common genes: " + ", ".join(common_genes)

plt.figtext(
    0.5,
    0.02,
    common_text,
    ha="center",
    va="bottom",
    fontsize=10,
    wrap=True
)

plt.tight_layout(rect=[0, 0.08, 1, 1])
plt.tight_layout()
plt.savefig(
    "results/plots/Fig4C.svg",
    bbox_inches="tight"
)

plt.show()
# Convert to sets
nissim_set = set(nissim_genes_fig1d)
our_set = set(our_genes_04)

# Common genes
common_genes = nissim_set & our_set

# Only in Nissim
nissim_only = nissim_set - our_set

# Only in our genes
our_only = our_set - nissim_set

print("Common genes:")
print(sorted(common_genes))

print("\nOnly in Nissim Fig 1D:")
print(sorted(nissim_only))

print("\nOnly in our genes ≥0.4:")
print(sorted(our_only))

#%% GENE SCORE WITH noisy-OR and contrast transform 

#Load and combine all scored variants

other_samples = pd.read_csv(
    'publication_figures/Datasets_Paper_Fig4.xlsx'
)

df = []

# ---------------------------------
# 1. Load other samples
# ---------------------------------
for _, row in tqdm.tqdm(other_samples.iterrows(), total=len(other_samples)):

    key = row['name']

    v = pd.read_csv(
        f'results/{key}/GATK/report/all_variants_scored.csv.gz',
        compression='gzip',
        index_col=0
    )

    v['sample'] = key
    v['class'] = row['type']

    df.append(v)

# ---------------------------------
# 2. Load iPSC samples
# ---------------------------------
datasets = pd.read_csv(
    'publication_figures/Datasets_Paper.xlsx'
)['name']

for dataset in tqdm.tqdm(datasets):

    key = f'{dataset}_RNAseq'

    v = pd.read_csv(
        f'results/{key}/GATK/report/all_variants_scored.csv.gz',
        compression='gzip',
        index_col=0
    )

    v['sample'] = dataset
    v['class'] = 'iPSCs'
    df.append(v)

# ---------------------------------
# 3. Concatenate all variants
# ---------------------------------
df = pd.concat(df, ignore_index=True)

# ---------------------------------
# 4. Check sample and variant counts
# ---------------------------------
print(df.groupby('class').agg(
    n_samples=('sample', 'nunique'),
    n_variants=('sample', 'size')
))

#%%

#GENE-LEVEL SCORE
gamma = 2
df["risk_score_transformed"] = df["normalized_final_score"] ** gamma

sample_class = (
    df[["sample", "class"]]
    .drop_duplicates()
    .set_index("sample")["class"]
)

# Harmonize gene annotations across datasets
missing_values = ["", "-", ".", "nan", "None", "NA"]

df["gene"] = (
    df["GENEINFO_resolved"]
    .replace(missing_values, np.nan)
    .fillna(df["GENEINFO"].replace(missing_values, np.nan))
)

def noisy_or(scores):
    scores = np.asarray(scores, dtype=float)
    scores = np.clip(scores, 0, 1)
    return 1 - np.prod(1 - scores)

gene_sample_noisyor = (
    df.groupby(["gene", "sample"])["risk_score_transformed"]
      .agg(noisy_or)
      .unstack(fill_value=0)
)


# keep only genes with nonzero total score
mat = gene_sample_noisyor.loc[gene_sample_noisyor.sum(axis=1) > 0].copy()

# select top genes by MAX gene-level noisy-OR score across iPSC samples

ipsc_samples = sample_class[sample_class == "iPSCs"].index
mat_ipsc = mat[ipsc_samples]

## gene selection

# ---------------------------------
top_n = 25

# Genes explicitly discussed in the manuscript
required_genes = [
    # DNA damage response and genome maintenance
    "TP53", "ATM", "ATR", "BRCA1", "FANCA", "BARD1",

    # Growth and survival signaling
    "RET", "AKT1", "PTCH1", "TSC1",

    # Epigenetic regulation
    "ARID2", "EP300"
]

# Maximum gene-level score across iPSC lines
gene_max = mat_ipsc.max(axis=1).sort_values(ascending=False)

# Check availability of required genes
required_present = [gene for gene in required_genes if gene in mat.index]
required_missing = [gene for gene in required_genes if gene not in mat.index]

if required_missing:
    print("Missing required genes:", required_missing)

# Fill remaining positions with highest-scoring genes
additional_genes = (
    gene_max
    .drop(index=required_present, errors="ignore")
    .head(max(0, top_n - len(required_present)))
    .index
    .tolist()
)

# Combine and rank by maximum iPSC score
selected_genes = required_present + additional_genes

top_genes = (
    gene_max.loc[selected_genes]
    .sort_values(ascending=False)
    .index
)
# Exclude CAR-T and T cells from visualization only
excluded_classes = ["CAR-T", "T cells"]

excluded_samples = sample_class[
    sample_class.isin(excluded_classes)
].index

# Subset heatmap
mat_sub = mat.loc[top_genes].drop(
    columns=excluded_samples,
    errors="ignore"
)



from matplotlib.colors import LinearSegmentedColormap

custom_reds = LinearSegmentedColormap.from_list(
    "custom_reds",
    [
        "#FFFFFF",  # white
        "#D66060",
        "#B30C0C",
        "#991111",
        '#4C0202'
    ]
)

# Define desired class order
class_order = ["iPSCs", "iPSC_inhouse", "tissue"]

# Get class labels for samples included in the heatmap
sample_order = sample_class.reindex(mat_sub.columns)

# Sort samples by class
ordered_samples = (
    sample_order
    .sort_values(
        key=lambda x: pd.Categorical(
            x,
            categories=class_order,
            ordered=True
        ),
        kind="stable"
    )
    .index
)

# Reorder heatmap columns
mat_sub = mat_sub.loc[:, ordered_samples]

# clustermap
g = sns.clustermap(
    mat_sub,
    cmap=custom_reds,
    metric="euclidean",
    method="average",
    col_cluster=False,
    row_cluster=False,
    figsize=(16, 15),
    xticklabels=True,
    yticklabels=True,
    dendrogram_ratio=(0.15, 0.12),
    cbar_kws={"label": "Gene-level risk score (noisy-OR)"}
)

ordered_classes = sample_class.reindex(mat_sub.columns)

for i in range(1, len(ordered_classes)):
    if ordered_classes.iloc[i] != ordered_classes.iloc[i - 1]:
        g.ax_heatmap.axvline(
            i,
            color="black",
            linewidth=1.2
        )

g.ax_heatmap.set_xlabel("Samples")
g.ax_heatmap.set_ylabel("Genes")

plt.rcParams["svg.fonttype"] = "none"

plt.savefig(
    "results/plots/Fig4D.svg",
    bbox_inches="tight"
)




#%% sample-level additive score distribution

### first get actual gene coverage for each gene 

gtf_file = "data/resources/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf"
saf_file = "data/resources/genes.saf"
threads = 30


def run_cmd(cmd, shell=False):
    print("Running:", cmd if isinstance(cmd, str) else " ".join(cmd))
    subprocess.run(cmd, shell=shell, check=True)


# 1. Create SAF from GTF
saf_tmp = Path(saf_file).with_suffix(".saf.tmp")

awk_cmd = rf"""awk '$3=="gene" {{
  match($0, /gene_id "([^"]+)"/, a);
  print a[1]"\t"$1"\t"$4"\t"$5"\t"$7
}}' {gtf_file} > {saf_tmp}
"""

run_cmd(awk_cmd, shell=True)

with open(saf_file, "w") as out:
    out.write("GeneID\tChr\tStart\tEnd\tStrand\n")
    with open(saf_tmp) as tmp:
        out.writelines(tmp)

saf_tmp.unlink()

datasets = (
    df[["sample", "class"]]
    .drop_duplicates()
    .reset_index(drop=True)
)

for _, dataset in datasets.iterrows():
    sample = dataset["sample"]
    data_class = dataset["class"]

    print(sample, data_class)

    if data_class == "iPSCs":
        #bam = Path(f"data/{sample}_RNAseq/STARaligner/Aligned_sorted.out.bam")
        bam = Path(f"results/{sample}_RNAseq/GATK/HCbamout.bam")
    else:
        bam = Path(f"results/{sample}/GATK/HCbamout.bam")

    if not bam.exists():
        print(f"Skipping {sample}: BAM not found: {bam}")
        continue

    output_dir = Path(f"data/{sample}/featureCounts_gene_body")
    output_dir.mkdir(parents=True, exist_ok=True)

    output_file = output_dir / f"{sample}.gene_body_counts.txt"

    cmd = [
    "featureCounts",
    "-T", str(threads),
    "-F", "SAF",
    "-a", saf_file,
    "-p",
    "--countReadPairs",
    "-o", str(output_file),
    str(bam),
]

    run_cmd(cmd)


### count the number of genes with min count 10
gene_threshold = 10

genes_detected = {}

for _, dataset in datasets.iterrows():
    sample = dataset["sample"]
    fc_file = Path(
        f"data/{sample}/featureCounts_gene_body/{sample}.gene_body_counts.txt"
    )

    if not fc_file.exists():
        print(f"Missing: {fc_file}")
        continue

    # featureCounts output:
    # Geneid Chr Start End Strand Length sample.bam
    counts = pd.read_csv(fc_file, sep="\t", comment="#")

    count_col = counts.columns[-1]

    genes_detected[sample] = (counts[count_col] >= gene_threshold).sum()

genes_detected = pd.Series(genes_detected, name="genes_with_count_ge10")

print(genes_detected.sort_values())


# sample-wide score = sum of gene-level noisy-OR scores per sample
sample_scores_raw = gene_sample_noisyor.sum(axis=0)

#normalize by nr of genes with 10 reads
sample_scores = sample_scores_raw.div(
    genes_detected.reindex(sample_scores_raw.index)
)

# sort highest to lowest
sample_scores = sample_scores.sort_values(ascending=True)

# optional: save scores
sample_scores.to_csv("results/sample_wide_risk_scores.csv", header=["sample_wide_score"])

#%% bar plot sample-level scores
df = pd.read_csv(
    "results/sample_wide_risk_scores.csv",
    index_col=0
)

df.columns = ["score"]


# Assign sample classifications
sample_class = {name: "iPSC" for name in datasets}

sample_class.update(
    other_samples.set_index("name")["type"].to_dict()
)

# Assign groups
df["group"] = df.index.map(sample_class)

# Combine public and in-house iPSCs
df["group"] = df["group"].replace({
    "iPSC_inhouse": "iPSC",
    "tissue": "Tissue"
})

# Check for unclassified samples
print("Unclassified samples:", df.index[df["group"].isna()].tolist())

# Check sample counts per group
print(df["group"].value_counts())

selected_samples = [
    "HPSI0913i-diku_1",
    "HPSI0514i-tert_1",
    "ERR030872",
    "Donor1_RNAseq",
    "Donor2_RNAseq",
    "CART_07",
    "START_07"
]

# ------------------------------------------------------------
# 2. Colors
# ------------------------------------------------------------

bar_colors = {
    "iPSC":    "#F48C66",  # Orange
    "Tissue":  "#A7C26B",  # Green
    "CAR-T":   "#6D91CB",  # Blue
    "T cells": "#AD91C7"   # Purple
}

dot_colors = {
    "iPSC":    "#B84E2A",
    "Tissue":  "#587A28",
    "CAR-T":   "#345C99",
    "T cells": "#BD4B87"
}

# Order of bars
groups = ["iPSC", "Tissue", "T cells", "CAR-T"]
# Check group assignments
print(df.groupby("group")["score"].agg(["count", "mean", "std"]))

# Check for unmatched sample names
print("Unmatched samples:", df.index[df["group"].isna()].tolist())
fig, ax = plt.subplots(figsize=(6, 4))

rng = np.random.default_rng(42)

for i, group in enumerate(groups):

    subset = df[df["group"] == group]

    # Mean bar
    mean_score = subset["score"].mean()

    ax.bar(
        i,
        mean_score,
        width=0.6,
        color=bar_colors[group],
        alpha=0.8,
        zorder=1
    )

    # Jittered individual samples
    jitter = rng.uniform(-0.18, 0.18, len(subset))
    x_positions = i + jitter
    
    # Draw individual dots
    for x, (sample, row) in zip(x_positions, subset.iterrows()):
    
        selected = sample in selected_samples
    
        ax.scatter(
            x,
            row["score"],
            color=dot_colors[group],
            s=45 if selected else 35,
            alpha=1 if selected else 0.85,
            edgecolor="black" if selected else "white",
            linewidth=1.2 if selected else 0.5,
            zorder=4 if selected else 3
        )
    
        # Label selected samples
        if selected:
            ax.annotate(
                sample,
                (x, row["score"]),
                xytext=(7, 5),
                textcoords="offset points",
                fontsize=12,
                color="black",
                ha="left",
                va="bottom",
                zorder=5
            )
# ------------------------------------------------------------
# 4. Formatting
# ------------------------------------------------------------

group_labels = {
    "iPSC": "iPSC lines",
    "Tissue": "Tissue",
    "T cells": "T cells",
    "CAR-T": "CAR-T"
}

ax.set_xticks(range(len(groups)))
ax.set_xticklabels(
    [group_labels[g] for g in groups],
    fontsize=14
)

ax.set_ylabel(
    "Sample-wide cumulative gene risk score",
    fontsize=13
)

ax.tick_params(axis="y", labelsize=12)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.set_xlim(-0.5, len(groups) - 0.5)
ax.set_ylim(bottom=0)

plt.rcParams["svg.fonttype"] = "none"

plt.tight_layout()

plt.savefig(
    "results/plots/Fig4E.svg",
    bbox_inches="tight"
)

plt.show()
#%% pathway-level scores

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------

gmt_file = Path(
    "data/resources/msigdb_v2025.1.Hs_files_to_download_locally/"
    "msigdb_v2025.1.Hs_GMTs/h.all.v2025.1.Hs.symbols.gmt"
)

gene_threshold = 10
size_scale = 3

# Sample identifiers and display labels (in plotting order)
sample_labels = {
    "ERR030872": "ERR030872",
    "HPSI0514i-tert_1": "HPSI0514i\ntert_1",
    "HPSI0913i-diku_1": "HPSI0913i\ndiku_1",
    "Donor1_RNAseq": "Donor1",
    "Donor2_RNAseq": "Donor2",
    "CART_07": "CART_07"
}

# Selected pathways and display labels (in plotting order)
pathway_labels = {

    # Genome maintenance and cell-cycle regulation
    "HALLMARK_DNA_REPAIR": "DNA repair",
    "HALLMARK_P53_PATHWAY": "p53 pathway",
    "HALLMARK_APOPTOSIS": "Apoptosis",
    "HALLMARK_G2M_CHECKPOINT": "G2/M checkpoint",
    "HALLMARK_MYC_TARGETS_V1": "MYC targets V1",

    # Developmental and oncogenic signaling
    "HALLMARK_HEDGEHOG_SIGNALING": "Hedgehog signaling",
    "HALLMARK_NOTCH_SIGNALING": "Notch signaling",
    "HALLMARK_WNT_BETA_CATENIN_SIGNALING": "Wnt/β-catenin signaling",
    "HALLMARK_TGF_BETA_SIGNALING": "TGF-β signaling",
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING": "PI3K/AKT/mTOR signaling",

    # Immune function
    "HALLMARK_IL2_STAT5_SIGNALING": "IL-2/STAT5 signaling"
}

custom_reds = LinearSegmentedColormap.from_list(
    "custom_reds",
    ["#FFFFFF", "#D66060", "#B30C0C", "#991111", "#4C0202"]
)


# ------------------------------------------------------------
# 2. Load selected hallmark gene sets
# ------------------------------------------------------------

hallmarks = {}

with open(gmt_file) as f:
    for line in f:
        pathway, description, *genes = line.strip().split("\t")

        if pathway in pathway_labels:
            hallmarks[pathway] = set(genes)

pathway_order = [
    pathway for pathway in pathway_labels
    if pathway in hallmarks
]

print("Missing pathways:", set(pathway_labels) - set(hallmarks))


# ------------------------------------------------------------
# 3. Load detected genes for selected samples
# ------------------------------------------------------------

genes_detected_by_sample = {}

for sample in sample_labels:

    if sample not in gene_sample_noisyor.columns:
        print(f"Missing risk scores: {sample}")
        continue

    fc_file = Path(
        f"data/{sample}/featureCounts_gene_body/"
        f"{sample}.gene_body_counts.txt"
    )

    if not fc_file.exists():
        print(f"Missing gene counts: {sample}")
        continue

    counts = pd.read_csv(fc_file, sep="\t", comment="#")

    genes_detected_by_sample[sample] = set(
        counts.loc[
            counts.iloc[:, -1] >= gene_threshold,
            "Geneid"
        ]
    )

    print(
        f"{sample}: "
        f"{len(genes_detected_by_sample[sample]):,} detected genes"
    )

sample_order = list(genes_detected_by_sample)

risk_mat = gene_sample_noisyor[sample_order].copy()
risk_genes = set(risk_mat.index)


# ------------------------------------------------------------
# 4. Calculate pathway-level scores
# ------------------------------------------------------------

records = []

for pathway in pathway_order:

    pathway_genes = hallmarks[pathway]

    for sample in sample_order:

        detected = (
            pathway_genes
            & genes_detected_by_sample[sample]
            & risk_genes
        )

        n_detected = len(detected)
        n_total = len(pathway_genes)

        score = (
            risk_mat.loc[sorted(detected), sample].mean()
            if n_detected > 0 else 0
        )

        records.append({
            "pathway": pathway,
            "sample": sample,
            "score": score,
            "pct_hallmark_detected": 100 * n_detected / n_total,
            "n_detected_hallmark": n_detected,
            "n_total_hallmark": n_total
        })

hallmark_scores = pd.DataFrame(records)


# ------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------

x_map = {sample: i for i, sample in enumerate(sample_order)}
y_map = {pathway: i for i, pathway in enumerate(pathway_order)}

fig, ax = plt.subplots(figsize=(6, 5))

sc = ax.scatter(
    x=hallmark_scores["sample"].map(x_map),
    y=hallmark_scores["pathway"].map(y_map),
    c=hallmark_scores["score"],
    s=hallmark_scores["pct_hallmark_detected"] * size_scale,
    cmap=custom_reds,
    edgecolors="black",
    linewidths=0.3,
)

# Sample axis
ax.set_xticks(range(len(sample_order)))
ax.set_xticklabels(
    [sample_labels[s] for s in sample_order],
    rotation=90
)
ax.set_xlim(-0.5, len(sample_order) - 0.5)

# Pathway axis
ax.set_yticks(range(len(pathway_order)))
ax.set_yticklabels(
    [pathway_labels[p] for p in pathway_order]
)
ax.set_ylim(len(pathway_order) - 0.5, -0.5)

# Colorbar
cbar = fig.colorbar(sc, ax=ax, shrink=0.55)
cbar.set_label("Normalized risk score")

# Dot-size legend
legend_sizes = [10, 50, 100]

handles = [
    ax.scatter(
        [], [],
        s=size * size_scale,
        color="gray",
        edgecolors="black",
        linewidths=0.3
    )
    for size in legend_sizes
]

ax.legend(
    handles,
    [f"{size}%" for size in legend_sizes],
    title="% pathway detected",
    loc="upper left",
    bbox_to_anchor=(1.4, 0.7),
    frameon=False
)


# ------------------------------------------------------------
# 6. Save
# ------------------------------------------------------------

plt.rcParams["svg.fonttype"] = "none"

output_file = Path("results/plots/Fig4F.svg")
output_file.parent.mkdir(parents=True, exist_ok=True)

fig.savefig(output_file, dpi=300, bbox_inches="tight")

plt.show()

#%% which genes increase pathway scores 

contribution_records = []

for pathway in pathway_order:

    for sample in sample_order:

        detected = (
            hallmarks[pathway]
            & genes_detected_by_sample[sample]
            & risk_genes
        )

        if not detected:
            continue

        scores = risk_mat.loc[sorted(detected), sample]

        total_score = scores.sum()
        n_detected = len(detected)

        for gene, score in scores.items():

            contribution_records.append({
                "pathway": pathway,
                "sample": sample,
                "gene": gene,
                "gVaCS": score,
                "contribution_to_score": score / n_detected,
                "pct_contribution": (
                    100 * score / total_score
                    if total_score > 0 else 0
                )
            })

hallmark_gene_contributions = (
    pd.DataFrame(contribution_records)
    .sort_values(
        ["pathway", "sample", "gVaCS"],
        ascending=[True, True, False]
    )
    .reset_index(drop=True)
)

top_contributors = (
    hallmark_gene_contributions
    .groupby(["pathway", "sample"])
    .head(10)
    .reset_index(drop=True)
)

top_contributors.to_csv('results/pathway_contributions.csv')
