#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jan 29 19:13:44 2025

@author: rafaella
"""

import pandas as pd
import re
import os
import json
import numpy as np
import tqdm
import pickle
import random
import pysam
from pathlib import Path
import subprocess
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.gridspec import GridSpec
from matplotlib.colors import to_rgb, Normalize
from matplotlib.cm import ScalarMappable
import seaborn as sns
from venn import venn
from scipy.stats import spearmanr, bootstrap
from utils.annotationFunctions import get_gtf_annotation_info
from utils.publication_figures_utils import plot_risk_score_distribution_multiplemethods
from utils.vcfConversion_old import processVCFstoDFs
from utils.variantScoring import score_small, term_to_bucket, bucket_order


#%% read variant DB

variantdb = pd.read_csv('data/resources/annotationFiles/variantDB.csv.gz', compression = 'gzip')
with open('data/resources/chromAliases.pickle', 'rb') as handle:
    chrsDict  = pickle.load(handle)
    
variantdb["chrom"] = variantdb["chrom"].map(chrsDict)
variantdb['identifier_variant'] = variantdb['chrom'].astype(str) + '-' + variantdb['pos'].astype(str) + '-' + variantdb['ref'] + '-' + variantdb['alt']


#%% count and plot number of variants in each database


### count total no. of ALT alleles in dbSNP vcf file

pathTodbSNP = "data/resources/annotationFiles/GCF_000001405.40.gz"

dbsnp_vcf = pysam.VariantFile(pathTodbSNP)

dbsnp_total = sum(
    len(rec.alts)
    for rec in dbsnp_vcf
    if rec.alts is not None
)

dbsnp_vcf.close()

print(f"dbSNP ALT alleles: {dbsnp_total:,}")

### count toal no of variants in the other databases
total_counts = pd.Series({
    "ClinVar": variantdb["ClinVar_Pathogenicity"].notna().sum(),
    "COSMIC": variantdb["Cosmic_MutationID"].notna().sum(),
    "AlphaMissense": variantdb["AlphaMissense_Pathogenicity"].notna().sum(),
    "intOGen": variantdb["intOGen_Cancer"].notna().sum(),
    "VEP": None,       # predictions
    "dbSNP": dbsnp_total, #1371507172
    
})


#Variant subset sizes used for score validation

subset_counts = pd.Series({
    "ClinVar": 10_000,
    "COSMIC": None,       # not used for correlation comparison
    "AlphaMissense": 100_000,
    "intOGen": None,
    "dbSNP": 200_000,
    "VEP": 10_000,
})


# Colours
colors = {
    "ClinVar": "#4C72B0",
    "COSMIC": "#7A5EA8",
    "AlphaMissense": "#B56576",
    "intOGen":  "#B04607",
    "VEP": "#55A868",
    "dbSNP": "#E6B84A",
    
}


# Plot
fig, ax = plt.subplots(figsize=(4, 4))

x = range(len(total_counts))

for i, database in enumerate(total_counts.index):

    total = total_counts[database]
    subset = subset_counts[database]
    color = colors[database]

    # --------------------------------------------------------
    # Total database variants
    # light fill + dotted outline
    # --------------------------------------------------------
    if pd.notna(total):
        ax.bar(
            i,
            total,
            width=0.8,
            color=color,
            alpha=0.25,
            edgecolor=color,
            linewidth=1.5,
            linestyle=":",
            zorder=1
        )

    # --------------------------------------------------------
    # Subset used for comparison
    # solid colour + solid outline
    # --------------------------------------------------------
    if pd.notna(subset):
        ax.bar(
            i,
            subset,
            width=0.8,
            color=color,
            edgecolor=color,
            linewidth=1.5,
            zorder=2
        )


# ============================================================
# Labels
# ============================================================

ax.set_xticks(list(x))
ax.set_xticklabels(
    total_counts.index,
    rotation=45,
    ha="right"
)

ax.set_ylabel("Number of variants")
ax.set_yscale("log")

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)


# ============================================================
# Legend
# ============================================================

from matplotlib.patches import Patch

legend_elements = [
    Patch(
        facecolor="lightgray",
        edgecolor="black",
        linestyle=":",
        linewidth=1.5,
        label="Database variants"
    ),
    Patch(
        facecolor="gray",
        edgecolor="black",
        linewidth=1.5,
        label="Variants used for comparison"
    )
]

ax.legend(
    handles=legend_elements,
    frameon=False,
    fontsize=8
)


# Save
plt.rcParams["svg.fonttype"] = "none"
plt.tight_layout()
plt.savefig(
    "results/plots/Fig1B.svg",
    bbox_inches="tight"
)
plt.show()

#%% 4-way Venn Overlap


variant_id = "identifier_variant"  

# Define presence columns for each database
presence = {
    "ClinVar": "ClinVar_Pathogenicity",
    "COSMIC": "Cosmic_MutationID",
    "AlphaMissense": "AlphaMissense_Pathogenicity",
    "intOGen": "intOGen_Cancer",
}

# Build sets of unique variant identifiers
variant_sets = {
    name: set(
        variantdb.loc[variantdb[col].notna(), variant_id]
        .dropna()
        .astype(str)
    )
    for name, col in presence.items()
}

# Check total unique variants represented in each database
for name, variants in variant_sets.items():
    print(f"{name}: {len(variants):,}")


colors = {
    "ClinVar": "#4C72B0",
    "COSMIC": "#7A5EA8",
    "AlphaMissense": "#B54751",
    "intOGen": "#CF6C25",
}

fig, ax = plt.subplots(figsize=(9, 9))

venn(
    variant_sets,
    cmap=[colors[name] for name in variant_sets],
    ax=ax
)

plt.title("Overlap of variant annotations across databases",
          fontsize=16, pad=20)

plt.rcParams["svg.fonttype"] = "none"

plt.tight_layout()

plt.savefig(
    "results/plots/FigS1A.svg",
    bbox_inches="tight"
)

plt.show()

#%%Classify ClinVar
def classify_label(label):
    # If label is NaN or not a string, we treat it as uncertain
    if pd.isna(label):
      return None
  
    text = label.lower()
    
    # 1) Force "conflicting" or "uncertain significance" etc. to uncertain
    if 'conflicting interpretations' in text:
        return 'uncertain'
    if 'uncertain significance' in text:
        return 'uncertain'
    if 'not provided' in text:
        return 'uncertain'
    if 'no interpretation' in text:
        return 'uncertain'
    
    # 2) If it has "likely pathogenic" or "pathogenic" as separate words => pathogenic
    # Use \b (word boundary) so we don't match "pathogenic" inside "pathogenicity"
    if re.search(r'\blikely\s*pathogenic\b', text) or re.search(r'\bpathogenic\b', text):
        return 'pathogenic'
    
    # 3) Otherwise, if it has "benign" or "protective" => benign
    if re.search(r'\blikely\s*benign\b', text) or re.search(r'\bbenign\b', text) or re.search(r'\bprotective\b', text):
        return 'benign'
    
    # 4) Everything else => uncertain
    return 'uncertain'

# Three Python lists
pathogenic_labels = []
benign_labels = []
uncertain_labels = []

labels_ClinVar = variantdb.ClinVar_Pathogenicity.unique()

# Classify each label
for lb in labels_ClinVar[1:]:
    category = classify_label(lb)
    if category == 'pathogenic':
        pathogenic_labels.append(lb)
    elif category == 'benign':
        benign_labels.append(lb)
    else:
        uncertain_labels.append(lb)

variantdb['ClinVar_Pathogenicity_Class'] = variantdb['ClinVar_Pathogenicity'].apply(classify_label)


#%% plot class mismatch alpham and clinvar 
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
# Keep only rows where both annotations exist
df = variantdb[
    variantdb['AlphaMissense_Pathogenicity'].notna() &
    variantdb['ClinVar_Pathogenicity_Class'].notna()
].copy()

# Standardize AlphaMissense labels
alpha_map = {
    'likely_benign': 'benign',
    'likely_pathogenic': 'pathogenic',
    'ambiguous': 'uncertain'
}

df['AlphaMissense_simple'] = (
    df['AlphaMissense_Pathogenicity']
    .str.lower()
    .map(alpha_map)
)

# Standardize ClinVar labels
clinvar_map = {
    'benign': 'benign',
    'pathogenic': 'pathogenic',
    'uncertain': 'uncertain'
}

df['ClinVar_simple'] = (
    df['ClinVar_Pathogenicity_Class']
    .str.lower()
    .map(clinvar_map)
)

# Remove anything unmapped
df = df[
    df['AlphaMissense_simple'].notna() &
    df['ClinVar_simple'].notna()
]

# Confusion matrix
cm = pd.crosstab(
    df['ClinVar_simple'],
    df['AlphaMissense_simple']
)

# Reverse row order
cm = cm.iloc[::-1]

print(cm)

plt.figure(figsize=(6,5))

ax = sns.heatmap(
    cm,
    annot=True,
    fmt='d',
    cmap="mako_r",
    linewidths=0.5,
    linecolor='white'
)


plt.xlabel("AlphaMissense prediction")
plt.ylabel("ClinVar annotation")


plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/Fig1g.svg")
plt.show()

#%% clinavar classes vs somatic

df = variantdb.copy()

# Keep only rows where BOTH annotations exist
df = df[
    df['ClinVar_Pathogenicity_Class'].notna() &
    df['Cosmic_somaticStatus'].notna()
].copy()

# Simplify ClinVar labels
df['ClinVar_simple'] = (
    df['ClinVar_Pathogenicity_Class']
    .str.lower()
)

# Simplify COSMIC labels
somatic_map = {
    'Confirmed somatic variant': 'somatic',
    'Reported in another cancer sample as somatic': 'somatic',
    'Variant of unknown origin': 'unknown',
    'Not specified': 'unknown'
}

df['COSMIC_simple'] = (
    df['Cosmic_somaticStatus']
    .map(somatic_map)
)

# Remove anything unmapped
df = df[df['COSMIC_simple'].notna()]

# Count combinations
counts = (
    df.groupby(['ClinVar_simple', 'COSMIC_simple'])
      .size()
      .unstack(fill_value=0)
)

# Diverging barplot


left_vals = -counts['unknown']
right_vals = counts['somatic']

fig, ax = plt.subplots(figsize=(6,5))

# Better contrasting colors
unknown_color = "#84ADA7"   # muted blue
somatic_color = "#DE6A40"   # muted red

ax.barh(
    counts.index,
    left_vals,
    color=unknown_color,
    label='Unknown origin',
    height = 0.5
)

ax.barh(
    counts.index,
    right_vals,
    color=somatic_color,
    label='Somatic',
    height = 0.5
)

ax.axvline(0, color='black', linewidth=1.5)

ax.set_xlabel("Number of variants")
ax.set_ylabel("ClinVar annotation")

# Clean style
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# Positive tick labels on both sides
xticks = ax.get_xticks()
neg_ticks = [x for x in xticks if x < 0]

max_pos = max([x for x in xticks if x > 0])

pos_ticks = np.arange(0, max_pos + 1, 10000)

new_ticks = list(neg_ticks) + list(pos_ticks)

ax.set_xticks(new_ticks)

# Show absolute values as labels
ax.set_xticklabels([str(abs(int(x))) for x in new_ticks])

# Positive tick labels on both sides


ax.legend(title = 'COSMIC status', frameon=False)
ax.set_yticklabels(
    ax.get_yticklabels(),
    rotation=90,
    va = 'center'
)

plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/Fig1H.svg")

plt.show()

#%%% ANNOTATE POSITIONS OF VARIANTSDB


with open('data/resources/gtfDictNCBI_new.pickle', 'rb') as handle:
    gtfDict = pickle.load(handle)
       

def variant_df_to_vcf(df, output_vcf):
    '''
    Turn variant from dataframe into a vcf for annotation. 
    '''
    output_vcf = Path(output_vcf)

    # Create parent directories
    output_vcf.parent.mkdir(parents=True, exist_ok=True)

    chrom_order = {
        **{f"chr{i}": i for i in range(1, 23)},
        "chrX": 23,
        "chrY": 24,
        "chrM": 25,
        "chrMT": 25,
    }

    df = df.copy()
    df["pos"] = df["pos"].astype(int)

    # Sort variants
    df["_chrom_order"] = df["chrom"].map(chrom_order)

    unknown = df.loc[df["_chrom_order"].isna(), "chrom"].unique()

    if len(unknown) > 0:
        print("Warning: chromosomes not in standard ordering:")
        print(unknown)

    df["_chrom_order"] = df["_chrom_order"].fillna(999)

    df = (
        df.sort_values(
            ["_chrom_order", "chrom", "pos"],
            kind="mergesort"
        )
        .drop(columns="_chrom_order")
        .reset_index(drop=True)
    )

    # First write uncompressed VCF
    if str(output_vcf).endswith(".gz"):
        output_vcf = Path(str(output_vcf)[:-3])

    contigs = sorted(
        df["chrom"].astype(str).unique(),
        key=lambda x: chrom_order.get(x, 999)
    )

    has_dbsnp_class = "dbsnp_class" in df.columns

    with open(output_vcf, "w") as f:

        # Header
        f.write("##fileformat=VCFv4.2\n")
        f.write("##reference=GRCh38\n")

        for chrom in contigs:
            f.write(f"##contig=<ID={chrom}>\n")

        if has_dbsnp_class:
            f.write(
                '##INFO=<ID=DBSNP_CLASS,Number=1,Type=String,'
                'Description="dbSNP allele classification: COMMON or RARE">\n'
            )

        f.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        )

        # Records
        for _, row in df.iterrows():

            if has_dbsnp_class and pd.notna(row["dbsnp_class"]):
                info = f"DBSNP_CLASS={row['dbsnp_class']}"
            else:
                info = "."

            f.write(
                f"{row['chrom']}\t"
                f"{int(row['pos'])}\t"
                f"{row['identifier_variant']}\t"
                f"{row['ref']}\t"
                f"{row['alt']}\t"
                f".\t"
                f"PASS\t"
                f"{info}\n"
            )

    print(f"Variants: {len(df):,}")

    # BGZF compression
    subprocess.run(
        ["bgzip", "-f", str(output_vcf)],
        check=True
    )

    compressed_vcf = Path(str(output_vcf) + ".gz")

    # Create tabix index
    subprocess.run(
        ["tabix", "-f", "-p", "vcf", str(compressed_vcf)],
        check=True
    )

    return compressed_vcf
#%% ClinVar subset scoring


clin_order = [
    "Benign",
    "Likely benign",
    "Uncertain significance",
    "Likely pathogenic",
    "Pathogenic"
]
clin_palette = ['#4C6EDB', '#7B8FD6', '#A6D6BD', '#E3964F', '#E36646']


df_clin = variantdb[variantdb["ClinVar_Pathogenicity"].isin(clin_order)].copy()

#subset
df_clin = df_clin.sample(n = 10000, random_state=12)

#turn to vcf 
pathToOutputVCF = variant_df_to_vcf(
    df_clin,
    "results/annotated_variantDB_subset_ClinVar/simulated/variants.vcf.gz"
)


print ('Annotating variants...')
## annotate
subprocess.run([
    "python",
    "variantAnnotation.py",
    "results/annotated_variantDB_subset_ClinVar/simulated/variants.vcf.gz",
    "annotated_variantDB_subset_ClinVar",
    "30",
    "simulated"
], check=True)


#turn back to df
print ('Making it into df again')
#JSON file with pathogenicity annotations
pathToAnnotDict = 'data/resources/annotationFiles/variantDB_new.json'
f = open(pathToAnnotDict)
annotDict = json.load(f)
processVCFstoDFs ('annotated_variantDB_subset_ClinVar', annotDict)


print ('Reading new csv')
df_clin = pd.read_csv(os.path.join ('results', 'annotated_variantDB_subset_ClinVar', 'allAnnotated.csv'), index_col=0)

print ('Scoring')
#score
df_clin = score_small(df_clin) 


plt.figure(figsize=(9, 6))


# Main violin plot
ax = sns.violinplot(
    data=df_clin,
    x="ClinVar_Pathogenicity",
    y="normalized_final_score",
    order=clin_order,
    palette=clin_palette,
    inner="quartile",
    cut=0,
    linewidth=1.2,
    saturation=0.8,
    bw=0.2
)

# ---- Define regions where dots should appear ----
dot_ranges = {
    "Benign": (0.39, 0.7),
    "Likely benign": (0.3, 0.7),
    "Uncertain significance": (0.4, 0.7),
    "Likely pathogenic": (0.08, 0.17),
    "Pathogenic": [(0.00, 0.09), (0.45, 0.70)]
}

# Collect filtered points
filtered = []

for cat in clin_order:

    subset = df_clin[df_clin["ClinVar_Pathogenicity"] == cat]

    ranges = dot_ranges[cat]

    # Handle single interval
    if isinstance(ranges, tuple):
        low, high = ranges
        keep = subset[
            (subset["normalized_final_score"] >= low) &
            (subset["normalized_final_score"] <= high)
        ]

    # Handle multiple intervals
    else:
        keep = pd.DataFrame()

        for low, high in ranges:
            tmp = subset[
                (subset["normalized_final_score"] >= low) &
                (subset["normalized_final_score"] <= high)
            ]
            keep = pd.concat([keep, tmp])

    filtered.append(keep)

filtered_df = pd.concat(filtered)

filtered_df.to_excel('clinvar_db_filt.xlsx')

# Overlay dots ONLY in selected regions
sns.stripplot(
    data=filtered_df,
    x="ClinVar_Pathogenicity",
    y="normalized_final_score",
    order=clin_order,
    palette=clin_palette,
    jitter=0.1,
    size=5,
    edgecolor="black",   # black outline
    linewidth=0.5,       # outline thickness
    alpha=1,
    ax=ax
)

# ---- Add sample counts above violins ----
counts = (
    df_clin["ClinVar_Pathogenicity"]
    .value_counts()
    .reindex(clin_order)
)

for i, cat in enumerate(clin_order):

    n = counts[cat]

    ymax = df_clin.loc[
        df_clin["ClinVar_Pathogenicity"] == cat,
        "normalized_final_score"
    ].max()

    ax.text(
        i,
        ymax + 0.03,
        f"n={n}",
        ha="center",
        va="bottom",
        fontsize=10,
    )

# Make violins slightly transparent
for collection in ax.collections:
    collection.set_alpha(0.75)


means = df_clin.groupby("ClinVar_Pathogenicity")["normalized_final_score"].mean()

for i, cat in enumerate(clin_order):
    if cat in means:
        ax.hlines(
            means[cat],
            i - 0.2,
            i + 0.2,
            colors="black",
            linewidth=2
        )

ax.set_title("Risk score by ClinVar pathogenicity")
ax.set_ylabel("VaCS")
ax.set_xlabel("")
ax.set_xticklabels([x.replace(" ", "\n") for x in clin_order], rotation=0)

sns.despine(ax=ax)
ax.grid(alpha=0.2)

plt.tight_layout()
plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/Fig1C.svg")
plt.show()


#%% AlphaMissense subset scoring


df_alpha = variantdb[variantdb["AlphaMissense_Pathogenicity"].notna()].sample(n = 100000, random_state=12)


#turn to vcf 
pathToOutputVCF = variant_df_to_vcf(
    df_alpha,
    "results/annotated_variantDB_subset_AlphaMissense/simulated/variants.vcf.gz"
)


print ('Annotating variants...')
## annotate
subprocess.run([
    "python",
    "variantAnnotation.py",
    "results/annotated_variantDB_subset_AlphaMissense/simulated/variants.vcf.gz",
    "annotated_variantDB_subset_AlphaMissense",
    "30",
    "simulated"
], check=True)


#turn back to df
print ('Making it into df again')
#JSON file with pathogenicity annotations
pathToAnnotDict = 'data/resources/annotationFiles/variantDB_new.json'
f = open(pathToAnnotDict)
annotDict = json.load(f)
processVCFstoDFs ('annotated_variantDB_subset_AlphaMissense', annotDict)


print ('Reading new csv')
df_alpha = pd.read_csv(os.path.join ('results', 'annotated_variantDB_subset_AlphaMissense', 'allAnnotated.csv'), index_col=0)

print ('Scoring')
#score
df_alpha = score_small(df_alpha) 

x = df_alpha ["AlphaMissense_Score"]
y = df_alpha["normalized_final_score"]

#filter of interest
alph_filtered = df_alpha[(df_alpha['AlphaMissense_Score']<0.2) & (df_alpha["normalized_final_score"]>0.45)]
alph_filtered.to_excel('alph_filt.xlsx')

mask = x.notna() & y.notna()

plt.figure(figsize=(8, 6))
ax = plt.gca()

ax.scatter(
    x[mask], y[mask],
    s=25,
    alpha=0.4,
    color="#544C91",
    edgecolor="black",
    linewidth=0.05,
    rasterized=True
)

sns.regplot(
    x=x,
    y=y,
    scatter=False,
    color="#F54927",
    ci=95,
    truncate=False,
    ax=ax,
    line_kws={
        "linewidth": 2.5,
    }
)


x_valid = x[mask].to_numpy()
y_valid = y[mask].to_numpy()

rho, p = spearmanr(x_valid, y_valid)

# Bootstrap 95% confidence interval
ci = bootstrap(
    (x_valid, y_valid),
    statistic=lambda a, b: spearmanr(a, b).statistic,
    paired=True,
    vectorized=False,
    confidence_level=0.95,
    n_resamples=1000,
    method="percentile",
    random_state=12
).confidence_interval

print(f"Spearman ρ = {rho:.4f}")
print(f"95% CI: [{ci.low:.4f}, {ci.high:.4f}]")

ax.text(
    0.98, 0.95,
    f"Spearman ρ = {rho:.3f}\n"
    f"95% CI [{ci.low:.4f}, {ci.high:.4f}]",
    transform=ax.transAxes,
    ha="right",
    va="top",
    fontsize=16,
    bbox=dict(facecolor="white", alpha=0.8, edgecolor="none")
)

ax.set_title("Risk score vs AlphaMissense")
ax.set_xlabel("AlphaMissense score")
ax.set_ylabel("VaCS")

ax.set_xlim(0, 1)
ax.set_ylim(bottom=0)


plt.tight_layout()
plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/Fig1D.svg")
plt.show()


#%% dbSNP subset scoring
pathTodbSNP = "data/resources/annotationFiles/GCF_000001405.40.gz"

os.makedirs('results/annotated_variantDB_subset_dbSNP/simulated', exist_ok = True)

def parse_alt_common_from_info(rec, threshold=0.01):
    """
    Classify each ALT allele using dbSNP population frequencies.

    COMMON:
        ALT frequency >= threshold in 1000Genomes.

    RARE:
        All available ALT frequencies across all sources are < threshold.

    UNKNOWN:
        Cannot classify as COMMON or RARE.
        For example, AF >= threshold in another source but not in 1000Genomes.

    Returns
    -------
    dict
        {ALT: "COMMON", "RARE", or "UNKNOWN"}
    """

    alts = rec.alts or ()
    result = {alt: "UNKNOWN" for alt in alts}

    freq_val = rec.info.get("FREQ")

    if freq_val is None:
        return result

    # Reconstruct FREQ because pysam splits on commas
    if isinstance(freq_val, tuple):
        freq_string = ",".join(map(str, freq_val))
    else:
        freq_string = str(freq_val)

    # Track frequencies separately
    all_frequencies = {alt: [] for alt in alts}
    genomes1000_frequencies = {alt: [] for alt in alts}

    for entry in freq_string.split("|"):

        if ":" not in entry:
            continue

        source, values = entry.split(":", 1)
        frequencies = values.split(",")

        # Expected:
        # REF, ALT1, ALT2, ...
        if len(frequencies) < len(alts) + 1:
            continue

        for i, alt in enumerate(alts):

            value = frequencies[i + 1]

            if value in {"", "."}:
                continue

            try:
                frequency = float(value)
            except (ValueError, TypeError):
                continue

            # Store frequency from any source
            all_frequencies[alt].append(frequency)

            # Store 1000 Genomes separately
            if source == "1000Genomes":
                genomes1000_frequencies[alt].append(frequency)

    # Classify each ALT
    for alt in alts:

        all_freqs = all_frequencies[alt]
        kg_freqs = genomes1000_frequencies[alt]

        # COMMON only if >=1% in 1000 Genomes
        if kg_freqs and any(f >= threshold for f in kg_freqs):
            result[alt] = "COMMON"

        # RARE only if ALL available frequencies are <1%
        elif all_freqs and all(f < threshold for f in all_freqs):
            result[alt] = "RARE"

        else:
            result[alt] = "UNKNOWN"

    return result


# Stratified  sampling:
# 50,000 COMMON + 50,000 RARE

n_per_class = 100_000
random.seed(12)

reservoir_common = []
reservoir_rare = []

n_seen_common = 0
n_seen_rare = 0

vcf = pysam.VariantFile(pathTodbSNP)

for rec in vcf:

    alt_classes = parse_alt_common_from_info(rec)

    for alt in rec.alts or ():

        dbsnp_class = alt_classes[alt]

        # Ignore alleles for which we could not determine the class
        if dbsnp_class not in {"COMMON", "RARE"}:
            continue

        chrom = chrsDict[rec.chrom]

        row = {
            "chrom": chrom,
            "pos": rec.pos,
            "id": rec.id,
            "ref": rec.ref,
            "alt": alt,
            "dbsnp_class": dbsnp_class,
            "identifier_variant": f"{chrom}-{rec.pos}-{rec.ref}-{alt}",
        }

        # -----------------------
        # COMMON reservoir
        # -----------------------
        if dbsnp_class == "COMMON":

            n_seen_common += 1

            if len(reservoir_common) < n_per_class:
                reservoir_common.append(row)

            else:
                j = random.randrange(n_seen_common)

                if j < n_per_class:
                    reservoir_common[j] = row

        # -----------------------
        # RARE reservoir
        # -----------------------
        elif dbsnp_class == "RARE":

            n_seen_rare += 1

            if len(reservoir_rare) < n_per_class:
                reservoir_rare.append(row)

            else:
                j = random.randrange(n_seen_rare)

                if j < n_per_class:
                    reservoir_rare[j] = row


vcf.close()


# Combine reservoirs
reservoir = reservoir_common + reservoir_rare

# Shuffle so COMMON/RARE aren't grouped
random.shuffle(reservoir)

#Make into df
df_dbsnp = pd.DataFrame(reservoir)

print("Total COMMON encountered:", f"{n_seen_common:,}")
print("Total RARE encountered:", f"{n_seen_rare:,}")
print()
print("Sample:")
print(df_dbsnp["dbsnp_class"].value_counts())
#turn to vcf 
pathToOutputVCF = variant_df_to_vcf(
    df_dbsnp,
    "results/annotated_variantDB_subset_dbSNP/simulated/variants.vcf.gz"
)


print ('Annotating variants...')
## annotate
subprocess.run([
    "python",
    "variantAnnotation.py",
    "results/annotated_variantDB_subset_dbSNP/simulated/variants.vcf.gz",
    "annotated_variantDB_subset_dbSNP",
    "30",
    "simulated"
], check=True)


#turn back to df
print ('Making it into df again')
#JSON file with pathogenicity annotations
pathToAnnotDict = 'data/resources/annotationFiles/variantDB_new.json'
f = open(pathToAnnotDict)
annotDict = json.load(f)
processVCFstoDFs ('annotated_variantDB_subset_dbSNP', annotDict)


print ('Reading new csv')
df_dbsnp = pd.read_csv(os.path.join ('results', 'annotated_variantDB_subset_dbSNP', 'allAnnotated.csv'), index_col=0)

print ('Scoring')
#score
df_dbsnp= score_small(df_dbsnp) 

### merge reservoir annotation
# Convert reservoir to DataFrame
reservoir_df = pd.DataFrame(reservoir)

reservoir_df = reservoir_df.rename(columns={
    "chrom": "CHROM",
    "pos": "POS",
    "ref": "REF",
    "alt": "ALT",
    "dbsnp_class": "DBSNP_CLASS"
})

# Keep only columns needed for annotation
reservoir_df = reservoir_df[
    ["CHROM", "POS", "REF", "ALT", "DBSNP_CLASS"]
].drop_duplicates(
    subset=["CHROM", "POS", "REF", "ALT"]
)

# Merge annotation into df_dbsnp
df_dbsnp = df_dbsnp.merge(
    reservoir_df,
    on=["CHROM", "POS", "REF", "ALT"],
    how="left"
)

# keep only annotated variants
df_dbsnp = df_dbsnp[df_dbsnp["DBSNP_CLASS"].isin(['COMMON', 'RARE'])].copy()




# collect risk scores by class
risk_by_class = {
    cls: df_dbsnp.loc[df_dbsnp["DBSNP_CLASS"] == cls, 'normalized_final_score'].dropna().values
    for cls in ['COMMON', 'RARE']
}

base_colors = {
    'COMMON': '#4C78A8',
    'RARE': '#E45756'
}

plt.figure(figsize=(6, 4))
bins = 50

labels_map = {
    'COMMON': 'Common',
    'RARE': 'Not common'
}

for cls in ['COMMON', 'RARE']:
    data = risk_by_class[cls]

    plt.hist(
        data,
        bins=bins,
        alpha=0.5,
        edgecolor=base_colors[cls],
        linewidth=1,
        label=labels_map[cls],
        color=base_colors[cls]
    )

plt.xlabel("VaCS", fontsize=16)
plt.xticks(fontsize=16)
plt.yticks(fontsize=16)
plt.ylabel("Number of variants (log scale)", fontsize=16)
plt.title("VaCS distribution by population annotation (dbSNP)", fontsize=16)
plt.legend(fontsize=16,)
plt.yscale("log")

plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/Fig1F.svg", bbox_inches = 'tight')


plt.show()


#%% VEP subset scoring
variantdb = pd.read_csv('data/resources/annotationFiles/variantDB.csv.gz', compression = 'gzip')
with open('data/resources/chromAliases.pickle', 'rb') as handle:
    chrsDict  = pickle.load(handle)
    
variantdb["chrom"] = variantdb["chrom"].map(chrsDict)
variantdb['identifier_variant'] = variantdb['chrom'].astype(str) + '-' + variantdb['pos'].astype(str) + '-' + variantdb['ref'] + '-' + variantdb['alt']


vep_order = ["LOW", "MODIFIER", "MODERATE", "HIGH"]
vep_palette = ['#2CB17E', '#3B7FB6', '#F2BF55', '#D1495B']


df_vep = variantdb.sample(n = 10000, random_state=12)


#turn to vcf 
pathToOutputVCF = variant_df_to_vcf(
    df_vep,
    "results/annotated_variantDB_subset_VEP/simulated/variants.vcf.gz"
)


print ('Annotating variants...')
## annotate
subprocess.run([
    "python",
    "variantAnnotation.py",
    "results/annotated_variantDB_subset_VEP/simulated/variants.vcf.gz",
    "annotated_variantDB_subset_VEP",
    "30",
    "simulated"
], check=True)


#turn back to df
print ('Making it into df again')
#JSON file with pathogenicity annotations
pathToAnnotDict = 'data/resources/annotationFiles/variantDB_new.json'
f = open(pathToAnnotDict)
annotDict = json.load(f)
processVCFstoDFs ('annotated_variantDB_subset_VEP', annotDict)


print ('Reading new csv')
df_vep = pd.read_csv(os.path.join ('results', 'annotated_variantDB_subset_VEP', 'allAnnotated.csv'), index_col=0)

print ('Scoring')
#score
df_vep = score_small(df_vep) 



bucket_colors = {
    "loss of function": "#d73027",                  # red
    "missense": "#fc8d59",                          # orange
    "synonymous": "#fee090",                        # light yellow
    "UTR": "#91bfdb",                               # light blue
    "splice region/intronic": "#4575b4",            # dark blue
    "noncoding/regulatory region": "#74c476",       # green
    "unknown": "#bdbdbd",                           # grey
}


def most_severe_term(cons_str):

    if pd.isna(cons_str) or cons_str in ["", "-"]:
        return np.nan

    terms = [t.strip() for t in cons_str.split(",") if t.strip()]

    recognized = [t for t in terms if t in term_to_bucket]

    if not recognized:
        return "unknown"

    for bucket in bucket_order:
        for term in recognized:
            if term_to_bucket[term] == bucket:
                return term

    return "unknown"

df_vep["VEP_CONSEQ_MOST_SEVERE"] = (
    df_vep["VEP_CONSEQ"]
    .apply(most_severe_term)
)


df_vep_cons = df_vep[
    df_vep["VEP_CONSEQ_MOST_SEVERE"].notna()
].copy()

# order categories by median risk score
conseq_order = (
    df_vep_cons
    .groupby("VEP_CONSEQ_MOST_SEVERE")["normalized_final_score"]
    .median()
    .sort_values()
    .index
    .tolist()
)

# map each consequence term -> bucket color
conseq_palette = {
    term: bucket_colors.get(
        term_to_bucket.get(term, "unknown"),
        "#bdbdbd"
    )
    for term in conseq_order
}

import numpy as np
import textwrap

plt.figure(figsize=(15, 6))
ax = plt.gca()

ax = sns.violinplot(
    data=df_vep_cons,
    x="VEP_CONSEQ_MOST_SEVERE",
    y="normalized_final_score",
    order=conseq_order,
    palette=conseq_palette,
    inner=None,
    cut=0,
    linewidth=1.2,
    saturation=0.8,
    bw=0.2,
    width=0.9,          # wider violins
    ax=ax
)

# Make categories use more of the horizontal space
ax.set_xlim(-0.55, len(conseq_order) - 0.45)

# Mean lines
means = df_vep_cons.groupby("VEP_CONSEQ_MOST_SEVERE")["normalized_final_score"].mean()

for i, cat in enumerate(conseq_order):
    if cat in means:
        ax.hlines(
            means[cat],
            i - 0.25,
            i + 0.25,
            colors="black",
            linewidth=2
        )

# ---- Add dots only for outliers ----

dot_ranges = {
    "downstream_gene_variant": (0.22, 0.30),
    "intron_variant": (0.22, 0.30),
    "missense_variant": (0.48, 0.56),
    "start_lost": [(0.00, 0.05)],
    "stop_lost": [(0.00, 0.05)],
    "stop_gained": [(0.00, 0.05), (0.56, 0.70)]
}

filtered = []

for cat, ranges in dot_ranges.items():

    sub = df_vep_cons[
        df_vep_cons["VEP_CONSEQ_MOST_SEVERE"] == cat
    ]

    # Single interval
    if isinstance(ranges, tuple):
        low, high = ranges

        keep = sub[
            (sub["normalized_final_score"] >= low) &
            (sub["normalized_final_score"] <= high)
        ]

    # Multiple intervals
    else:
        keep = pd.DataFrame()

        for low, high in ranges:

            tmp = sub[
                (sub["normalized_final_score"] >= low) &
                (sub["normalized_final_score"] <= high)
            ]

            keep = pd.concat([keep, tmp])

    filtered.append(keep)

filtered_df = pd.concat(filtered)
filtered_df.to_excel('vep_filt.xlsx')


sns.stripplot(
    data=filtered_df,
    x="VEP_CONSEQ_MOST_SEVERE",
    y="normalized_final_score",
    order=conseq_order,
    palette=conseq_palette,
    jitter=0.18,
    size=3,
    edgecolor="black",
    linewidth=0.4,
    alpha=0.9,
    ax=ax
)

# ---- Add sample counts ----

counts = (
    df_vep_cons["VEP_CONSEQ_MOST_SEVERE"]
    .value_counts()
    .reindex(conseq_order)
)

for i, cat in enumerate(conseq_order):

    n = counts[cat]

    ymax = df_vep_cons.loc[
        df_vep_cons["VEP_CONSEQ_MOST_SEVERE"] == cat,
        "normalized_final_score"
    ].max()

    ax.text(
        i,
        ymax + 0.025,
        f"n={n}",
        ha="center",
        va="bottom",
        fontsize=8,
        rotation=90
    )

# Better x labels
wrapped_labels = [
    "\n".join(textwrap.wrap(x.replace("_", " "), width=12))
    for x in conseq_order
]

ax.set_xticklabels(
    wrapped_labels,
    rotation=90,
    ha="center",
    fontsize=10
)

ax.set_title("Risk score by VEP consequence")
ax.set_ylabel("Risk score")
ax.set_xlabel("")

sns.despine(ax=ax)
ax.grid(alpha=0.2, axis="y")

plt.tight_layout()
plt.rcParams["svg.fonttype"] = "none"

plt.savefig(
    "results/plots/Fig1E.svg",
    bbox_inches="tight"
)

plt.show()


#%% #%% VaCS on diff annotation profiles

variantdb["intOGen_class"] = (
    variantdb["intOGen_Cancer"]
    .str.extract(r"(?i)\b(Driver|Passenger)\s*:", expand=False)
    .str.capitalize()
    .fillna("None")
)

variantdb["n_annotations"] = (
    variantdb["ClinVar_Pathogenicity"].notna().astype(int)
    + variantdb["Cosmic_somaticStatus"].notna().astype(int)
    + variantdb["AlphaMissense_Score"].notna().astype(int)
    + variantdb["intOGen_class"].isin(["Driver", "Passenger"]).astype(int)
)


#This subsets all variants with different combinations of annotations and then vacs scores them
#move below, after defining variant_df_to_vcf

RANDOM_STATE = 12

sample_sizes = {
    1: 5000,
    2: 10000,
    3: 10000,
    4: None  # Keep all variants with four annotations
}

selected = []

for n, sample_size in sample_sizes.items():

    group = variantdb[variantdb["n_annotations"] == n]

    if sample_size is None:
        subset = group.copy()
    else:
        subset = group.sample(
            n=min(sample_size, len(group)),
            random_state=RANDOM_STATE
        )

    selected.append(subset)

df_combined = pd.concat(selected, ignore_index=True)

print("Selected variants:")
print(df_combined["n_annotations"].value_counts().sort_index())
print("Total:", len(df_combined))


pathToOutputVCF = variant_df_to_vcf(
    df_combined,
    "results/annotated_variantDB_subset_Combined/simulated/variants.vcf.gz"
)

print("VCF created:", pathToOutputVCF)


import subprocess
import os
import json

print("Annotating variants...")

subprocess.run([
    "python",
    "variantAnnotation.py",
    "results/annotated_variantDB_subset_Combined/simulated/variants.vcf.gz",
    "annotated_variantDB_subset_Combined",
    "30",
    "simulated"
], check=True)

print("Processing annotations...")

with open("data/resources/annotationFiles/variantDB_new.json") as f:
    annotDict = json.load(f)

processVCFstoDFs(
    "annotated_variantDB_subset_Combined",
    annotDict
)

print("Reading annotated variants...")

df_scored = pd.read_csv(
    "results/annotated_variantDB_subset_Combined/allAnnotated.csv",
    index_col=0,
    low_memory=False
)

print("Calculating VaCS...")

df_scored = score_small(df_scored)

print(df_scored.columns)


OUTPUT_DIR = "results/plots/paper"
os.makedirs(OUTPUT_DIR, exist_ok=True)

df = df_scored.copy()


def clinvar_weight(value):
    clin = str(value).lower()

    if "pathogenic" in clin and "likely" not in clin:
        return 1.0
    elif "likely pathogenic" in clin:
        return 0.9
    elif any(x in clin for x in ["vus", "uncertain", "conflicting"]):
        return 0.5
    elif "benign" in clin:
        return 0.0

    return 0.0


def cosmic_weight(value):
    mapping = {
        "Confirmed somatic variant": 1.0,
        "Reported in another cancer sample as somatic": 0.5,
        "Variant of unknown origin": 0.25,
    }
    return mapping.get(value, 0.0)


def intogen_weight(value):
    prefix = str(value).split(":")[0]

    if prefix == "Driver":
        return 1.0
    elif prefix == "Passenger":
        return 0.5

    return 0.0


df["ClinVar_weight"] = df["ClinVar_Pathogenicity"].map(
    clinvar_weight
)

df["COSMIC_weight"] = df["Cosmic_somaticStatus"].map(
    cosmic_weight
)

df["intOGen_weight"] = df["intOGen_Cancer"].map(
    intogen_weight
)

df["AlphaMissense_weight"] = pd.to_numeric(
    df["AlphaMissense_Score"],
    errors="coerce"
).fillna(0)


df["Location_raw"] = pd.to_numeric(
    df["score_location"],
    errors="coerce"
)

df["GeneTier_raw"] = pd.to_numeric(
    df["gene_score"],
    errors="coerce"
)

df["VEP_raw"] = pd.to_numeric(
    df["vep_score"],
    errors="coerce"
)

df["VaCS"] = pd.to_numeric(
    df["normalized_final_score"],
    errors="coerce"
)

# For visualisation, normalize each scoring factor to 0–1.
#
# Location: 0–1
# Gene tier: original score 1–2
# VEP: original score 0.1–2
#
# These transformations affect ONLY the heatmap.

df["Location_weight"] = df["Location_raw"]

df["GeneTier_weight"] = (
    df["GeneTier_raw"] - 1.0
).clip(0, 1)

df["VEP_weight"] = (
    df["VEP_raw"] / 2.0
).clip(0, 1)

sources = [
    "ClinVar",
    "COSMIC",
    "intOGen",
    "AlphaMissense",
    "Location",
    "GeneTier",
    "VEP"
]

colors = {
    "ClinVar": "#4C72B0",
    "COSMIC": "#7A5EA8",
    "AlphaMissense": "#B56576",
    "intOGen":  "#B04607",
    "Location": "#E9B44C",
    "GeneTier": "#9E2C2C",
    "VEP": "#55A868"
}

weight_cols = [
    source + "_weight"
    for source in sources
]

df = df.dropna(
    subset=["VaCS"] + weight_cols
).copy()

# ============================================================
# 3. Create annotation profiles
#
# We retain three categories per factor for grouping.
# Actual mean weights are displayed in the heatmap.
# ============================================================

def categorize_clinvar(score):
    if score == 0:
        return 0
    elif score <= 0.5:
        return 1
    return 2


def categorize_cosmic(score):
    if score == 0:
        return 0
    elif score <= 0.5:
        return 1
    return 2


def categorize_intogen(score):
    if score == 0:
        return 0
    elif score <= 0.5:
        return 1
    return 2


def categorize_alphamissense(score):
    if score <= 0:
        return 0
    elif score <= 0.66:
        return 1
    return 2


def categorize_location(score):
    if score <= 0:
        return 0
    elif score < 1:
        return 1
    return 2


def categorize_gene(score):
    if score <= 0:
        return 0
    elif score < 1:
        return 1
    return 2


def categorize_vep(score):
    if score <= 0.25:
        return 0
    elif score < 0.75:
        return 1
    return 2


categorization = {
    "ClinVar": categorize_clinvar,
    "COSMIC": categorize_cosmic,
    "intOGen": categorize_intogen,
    "AlphaMissense": categorize_alphamissense,
    "Location": categorize_location,
    "GeneTier": categorize_gene,
    "VEP": categorize_vep
}

for source in sources:
    df[source + "_level"] = df[
        source + "_weight"
    ].map(categorization[source])

level_cols = [
    source + "_level"
    for source in sources
]

df["profile"] = list(
    map(tuple, df[level_cols].to_numpy())
)

#4. Select profiles

df["VaCS_bin"] = pd.cut(
    df["VaCS"],
    bins=[0, 0.2, 0.3, 0.4, 0.5, 0.6, 1.0],
    labels=[
        "0–0.2",
        "0.2–0.3",
        "0.3–0.4",
        "0.4–0.5",
        "0.5–0.6",
        ">0.6"
    ],
    include_lowest=True
)

# Summarize each profile within each VaCS interval
candidates = (
    df.groupby(
        ["VaCS_bin", "profile"],
        observed=True
    )
    .agg(
        n_in_bin=("VaCS", "size")
    )
    .reset_index()
)

selected_profiles = []
N_PER_BIN = 10

for vacs_bin in df["VaCS_bin"].cat.categories:

    subset = candidates[
        candidates["VaCS_bin"] == vacs_bin
    ].copy()

    subset = subset.sort_values(
        "n_in_bin",
        ascending=False
    )

    chosen = []

    for _, row in subset.iterrows():

        profile = row["profile"]

        if profile in selected_profiles:
            continue

        # Prefer profiles with distinct location,
        # gene-tier and VEP combinations.
        context = profile[4:]

        if any(
            p[4:] == context
            for p in chosen
        ):
            continue

        chosen.append(profile)
        selected_profiles.append(profile)

        if len(chosen) >= N_PER_BIN:
            break

# Summarize selected profiles using ALL variants
# belonging to each profile.
summary = (
    df[df["profile"].isin(selected_profiles)]
    .groupby("profile")
    .agg(
        n_variants=("VaCS", "size"),
        mean_VaCS=("VaCS", "mean"),
        median_VaCS=("VaCS", "median")
    )
    .reset_index()
)

# Mean annotation weights per profile
profile_means = (
    df.groupby("profile")[weight_cols]
    .mean()
)

summary["mean_evidence"] = summary["profile"].apply(
    lambda p: profile_means.loc[[p]].iloc[0].sum()
)

# Order by mean VaCS
summary = summary.sort_values(
    "mean_VaCS",
    ascending=False
).reset_index(drop=True)

profiles = summary["profile"].tolist()
n_groups = len(profiles)

print(
    "Variants represented:",
    summary["n_variants"].sum(),
    "/",
    len(df)
)
# 5. Mean scoring-factor weights per profile

weight_matrix = np.array([
    profile_means.loc[[profile], weight_cols]
    .iloc[0]
    .to_numpy(dtype=float)
    for profile in profiles
])

weight_matrix = np.clip(weight_matrix, 0, 1)

# 6. Continuous colour intensity

def weighted_color(hex_color, weight):

    weight = np.clip(float(weight), 0, 1)

    rgb = np.array(to_rgb(hex_color))

    return tuple(
        (1 - weight) * np.ones(3)
        + weight * rgb
    )

# 7. Figure layout

fig = plt.figure(
    figsize=(13.5, max(7, n_groups * 0.38 + 2))
)

gs = GridSpec(
    1, 2,
    figure=fig,
    width_ratios=[2.5, 5],
    wspace=0.08
)

ax_heat = fig.add_subplot(gs[0, 0])
ax_violin = fig.add_subplot(gs[0, 1])

y_positions = np.arange(n_groups)

# 8. Weighted heatmap

for j, source in enumerate(sources):

    for i in range(n_groups):

        weight = weight_matrix[i, j]

        ax_heat.add_patch(
            plt.Rectangle(
                (j - 0.45, i - 0.4),
                0.9,
                0.8,
                facecolor=weighted_color(
                    colors[source],
                    weight
                ),
                edgecolor="white",
                linewidth=1
            )
        )

ax_heat.set_xlim(
    -0.5,
    len(sources) - 0.5
)

ax_heat.set_ylim(
    n_groups - 0.5,
    -0.5
)

ax_heat.set_xticks(
    np.arange(len(sources))
)

ax_heat.set_xticklabels(
    [
        "ClinVar",
        "COSMIC",
        "intOGen",
        "AlphaMissense",
        "Genomic\nlocation",
        "COSMIC\nGene Census",
        "VEP"
    ],
    rotation=90,
    ha="center",
    fontsize=10
)

ax_heat.set_yticks(y_positions)
ax_heat.set_yticklabels([])

ax_heat.tick_params(
    axis="both",
    length=0
)

for spine in ax_heat.spines.values():
    spine.set_visible(False)

ax_heat.set_title(
    "Weighted VaCS components",
    fontsize=11,
    pad=15
)


# 9. Horizontal violin plots

data = [
    df.loc[
        df["profile"] == profile,
        "VaCS"
    ].dropna().to_numpy()
    for profile in profiles
]

valid_indices = [
    i for i, values in enumerate(data)
    if len(values) >= 2 and np.ptp(values) > 0
]

if valid_indices:

    vp = ax_violin.violinplot(
        [data[i] for i in valid_indices],
        positions=y_positions[valid_indices],
        vert=False,
        widths=0.75,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        points=100
    )

    for body in vp["bodies"]:
        body.set_facecolor("#B9C5D3")
        body.set_edgecolor("#64748B")
        body.set_linewidth(0.8)
        body.set_alpha(1)

# Mean VaCS lines
for i, values in enumerate(data):

    mean_value = np.mean(values)

    ax_violin.plot(
        [mean_value, mean_value],
        [i - 0.32, i + 0.32],
        color="black",
        linewidth=1.6,
        zorder=10
    )

    if i not in valid_indices:
        ax_violin.plot(
            [values[0], values[0]],
            [i - 0.25, i + 0.25],
            color="#64748B",
            linewidth=3,
            zorder=9
        )

# 10. VaCS thresholds

ax_violin.axvline(
    0.4,
    color="#D1903D",
    linestyle="--",
    linewidth=1.5,
    label="VaCS = 0.4"
)

ax_violin.axvline(
    0.5,
    color="#C44E52",
    linestyle="--",
    linewidth=1.5,
    label="VaCS = 0.5"
)

ax_violin.set_xlim(0, 1)

ax_violin.set_ylim(
    n_groups - 0.5,
    -0.5
)

ax_violin.set_yticks([])

ax_violin.set_xlabel(
    "VaCS score",
    fontsize=11
)

ax_violin.set_title(
    "VaCS distribution",
    fontsize=11,
    pad=15
)

ax_violin.grid(
    axis="x",
    alpha=0.15
)

ax_violin.set_axisbelow(True)

ax_violin.spines["top"].set_visible(False)
ax_violin.spines["right"].set_visible(False)
ax_violin.spines["left"].set_visible(False)


# 11. Variant counts

for i, (values, count) in enumerate(
    zip(data, summary["n_variants"])
):

    label_x = min(
        np.max(values) + 0.025,
        0.92
    )

    ax_violin.text(
        label_x,
        i,
        f"n = {count:,}",
        va="center",
        ha="left",
        fontsize=8,
        color="#475569"
    )

# 12. Continuous black-and-white legend

sm = ScalarMappable(
    norm=Normalize(vmin=0, vmax=1),
    cmap="Greys"
)

sm.set_array([])

cax = fig.add_axes([
    0.09,
    0.055,
    0.25,
    0.012
])

cbar = fig.colorbar(
    sm,
    cax=cax,
    orientation="horizontal"
)

cbar.set_ticks([
    0,
    0.25,
    0.5,
    0.75,
    1
])

cbar.ax.tick_params(
    labelsize=8,
    length=2
)

cbar.set_label(
    "Relative scoring-factor weight",
    fontsize=9,
    labelpad=4
)

cbar.outline.set_visible(False)

# 13. Save
fig.subplots_adjust(
    left=0.06,
    right=0.97,
    top=0.92,
    bottom=0.18
)

plt.rcParams["svg.fonttype"] = "none"

fig.savefig("results/plots/FigS1D.svg", bbox_inches="tight")

plt.show()


#%% VaCS weights slider plot


# 1. Define individual annotation categories


annotations = {
    "ClinVar": [
        ("Pathogenic", 1.0),
        ("Likely\npathogenic", 0.9),
        ("Uncertain\nsignificance", 0.5),
        ("Likely\nbenign", 0.0),
        ("Benign", 0.0),
    ],

    "COSMIC": [
        ("Confirmed\nsomatic", 1.0),
        ("Reported\nsomatic", 0.5),
        ("Unknown\norigin", 0.25),
    ],

    "intOGen": [
        ("Driver", 1.0),
        ("Passenger", 0.5),
    ],

    "AlphaMissense": [
        ("Continuous\nscore", None),
    ],

    "Location": [
        ("Exonic", 1.0),
        ("Intronic", 0.5),
        ("Intergenic", 0.0),
    ],

    "GeneTier": [
        ("CGC\nTier 1", 2.0),
        ("CGC\nTier 2", 1.5),
        ("Other\ngenes", 1.0),
    ],

    "VEP": [
        ("Loss of\nfunction", 2.0),
        ("Missense", 1.5),
        ("Unknown", 1.0),
        ("Splice /\nintronic", 0.7),
        ("UTR", 0.5),
        ("Noncoding", 0.3),
        ("Synonymous", 0.1),
    ],
}

# 2. Use existing database colours

plot_colors = colors.copy()

plot_colors.setdefault("Location", "#E9B44C")
plot_colors.setdefault("GeneTier", "#8A9A5B")
plot_colors.setdefault("VEP", "#8B83C7")

# 3. Flatten annotations into individual columns

columns = []

for group, categories in annotations.items():
    for label, weight in categories:
        columns.append({
            "group": group,
            "label": label,
            "weight": weight,
            "position": weight
        })

n_columns = len(columns)

# 4. Increase horizontal space for AlphaMissense

x_positions = np.arange(n_columns, dtype=float)

ALPHAMISSENSE_EXTRA_SPACE = 2.0

am_idx = next(
    i for i, item in enumerate(columns)
    if item["group"] == "AlphaMissense"
)

# Move AlphaMissense to the centre of the additional space
x_positions[am_idx] += ALPHAMISSENSE_EXTRA_SPACE / 2

# Shift all subsequent columns
x_positions[am_idx + 1:] += ALPHAMISSENSE_EXTRA_SPACE

# Individual column widths
column_widths = np.full(n_columns, 0.92)

# Make AlphaMissense column wider
column_widths[am_idx] = 0.92 + ALPHAMISSENSE_EXTRA_SPACE


# 5. Plot

fig, ax = plt.subplots(
    figsize=(max(16, n_columns * 0.78), 7)
)

ax.set_xlim(
    x_positions[0] - 0.5,
    x_positions[-1] + 0.5
)

# Extended to 2.0
ax.set_ylim(-0.05, 2.22)

# 6. Draw individual columns

for i, item in enumerate(columns):

    group = item["group"]
    color = plot_colors[group]

    # Correct horizontal position
    x = x_positions[i]

    # Correct column width
    width = column_widths[i]

    rgb = np.array(to_rgb(color))

    background = (
        0.96 * np.ones(3)
        + 0.04 * rgb
    )

    # Column background
    ax.add_patch(
        Rectangle(
            (x - width / 2, 0),
            width,
            2.02,
            facecolor=background,
            edgecolor="white",
            linewidth=1,
            zorder=0
        )
    )

    position = item["position"]

    if position is None:

        # AlphaMissense: continuous 0-1 range
        ax.plot(
            [x, x],
            [0, 1],
            color=color,
            linewidth=7,
            alpha=0.8,
            solid_capstyle="round",
            zorder=3
        )

        ax.scatter(
            [x, x],
            [0, 1],
            color=color,
            s=35,
            zorder=4
        )

    else:

        # Horizontal marker at assigned weight
        ax.plot(
            [x - 0.30, x + 0.30],
            [position, position],
            color=color,
            linewidth=2,
            solid_capstyle="round",
            zorder=4
        )

        ax.scatter(
            x,
            position,
            s=100,
            color=color,
            edgecolor="white",
            linewidth=0.1,
            zorder=5
        )

# 7. Grouped coloured headers

group_ranges = {}

for i, item in enumerate(columns):

    group = item["group"]

    if group not in group_ranges:
        group_ranges[group] = [i, i]
    else:
        group_ranges[group][1] = i

header_labels = {
    "ClinVar": "ClinVar",
    "COSMIC": "COSMIC",
    "intOGen": "intOGen",
    "AlphaMissense": "AlphaMissense",
    "Location": "Genomic location",
    "GeneTier": "COSMIC Cancer Gene Census",
    "VEP": "VEP consequence"
}

for group, (start, end) in group_ranges.items():

    color = plot_colors[group]

    # Account for variable column widths
    left = (
        x_positions[start]
        - column_widths[start] / 2
    )

    right = (
        x_positions[end]
        + column_widths[end] / 2
    )

    # Coloured header
    ax.add_patch(
        Rectangle(
            (left, 2.075),
            right - left,
            0.105,
            facecolor=color,
            edgecolor="white",
            linewidth=1,
            clip_on=False,
            zorder=5
        )
    )

    ax.text(
        (left + right) / 2,
        2.127,
        header_labels[group],
        ha="center",
        va="center",
        fontsize=10,
        fontweight="bold",
        color="white",
        zorder=6
    )

# 
# 8. Annotation category labels

ax.set_xticks(x_positions)

ax.set_xticklabels(
    [item["label"] for item in columns],
    rotation=90,
    ha="center",
    va="top",
    fontsize=9
)

ax.tick_params(
    axis="x",
    length=0,
    pad=8
)

#
# 9. Y-axis and grid

ax.set_yticks(
    np.arange(0, 2.01, 0.2)
)

ax.set_ylabel(
    "Scoring weight",
    fontsize=12
)

ax.tick_params(
    axis="y",
    labelsize=10,
    length=0
)

ax.set_axisbelow(True)

for spine in ax.spines.values():
    spine.set_visible(False)

# 10. Save

plt.rcParams["svg.fonttype"] = "none"

fig.subplots_adjust(
    left=0.05,
    right=0.99,
    top=0.88,
    bottom=0.27
)

fig.savefig("results/plots/Fig1A.svg",bbox_inches="tight")

plt.show()