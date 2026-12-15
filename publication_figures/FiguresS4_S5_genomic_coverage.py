#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Aug  6 14:39:44 2025

@author: rafaella

By default, this script runs the analysis on the 30 iPSC datasets. 
The same code was used to generate the coverage plots for the two
in-house samples. 

"""


from collections import defaultdict
import pickle
import tqdm
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import subprocess
import os
import gzip
from random import sample
import seaborn as sns
from utils.annotationFunctions import createGTFdict
import utils.miscellaneous as misc
from matplotlib_venn import venn3, venn2
from collections import Counter
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed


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
    with open('data/resources/gtfDictNCBI.pickle', 'rb') as handle:
        gtfDict = pickle.load(handle)
except FileNotFoundError: #if the file hasn't been generated yet
    print ('GTF dictionary not found. Generating it..')
    #Read gtf file
    gtfFile = "data/resources/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf"
    #Create a dictionary of all genes 
    gtfDict = createGTFdict (gtfFile)

    with open('data/resources/gtfDictNCBI.pickle', 'wb') as handle:
        pickle.dump({k:v for k, v in gtfDict.items()}, handle)
    
    
## when doing coverage, use filters
#-q 20 : minimum mapping quality (filters ambiguously mapped reads; very important for exome)
#-Q 20 : minimum base quality (filters low-quality bases at read ends)
    
#%% Generate full coverage file 
from concurrent.futures import ProcessPoolExecutor, as_completed
print ('Generating full coverage file...')

cmds = [] 
for key in tqdm.tqdm(list(datasets)):
    for key2 in methods:
            pathToDataset =  f'data/{key}_{key2}'
            if key2 == 'RNAseq':
                pathToBam = f'{pathToDataset}/STARaligner/Aligned_sorted.out.bam'
            else:
                pathToBam = f'{pathToDataset}/bwa/Aligned_sorted.bam'
    
            command = f'samtools depth -q 20 -Q 20 {pathToBam}| gzip > {pathToDataset}/coveragePerPosition.txt.gz'
            
            if os.path.exists(pathToBam ):
                if 'coveragePerPosition.txt.gz' not in os.listdir(pathToDataset):
                    cmds.append(command)

# Number of parallel jobs = number of cores (or tweak as needed)
NCORES = 30   # or set to e.g. 8

def run_cmd(cmd):
    return subprocess.run(cmd, shell=True, executable="/bin/bash").returncode

# cmds = [...]  # your list of commands

results = {}
with ProcessPoolExecutor(max_workers=NCORES) as ex:
    futures = {ex.submit(run_cmd, cmd): cmd for cmd in cmds}
    for fut in as_completed(futures):
        cmd = futures[fut]
        rc = fut.result()
        results[cmd] = rc
        print(f"[{rc}] {cmd}")

# Check failures
failed = [c for c, rc in results.items() if rc != 0]
if failed:
    print("Some commands failed:", failed)

#%% Generate exon coverage file
from concurrent.futures import ProcessPoolExecutor, as_completed
print ('Generating exon coverage file...')
#Make bed file
exons_bed = "data/resources/exonic_positions.bed"

#If the bed files do not exist, make them
if not os.path.exists(exons_bed):
    misc.make_exonic_bed(exons_bed)

cmds = []    
         
### Get depth at every position in the file 
for key in tqdm.tqdm(datasets):
    for key2 in methods:
            pathToDataset =  f'data/{key}_{key2}'
            if key2 == 'RNAseq':
                pathToBam = f'{pathToDataset}/STARaligner/Aligned_sorted.out.bam'
            else:
                pathToBam = f'{pathToDataset}/bwa/Aligned_sorted.bam'
    
            command = f'samtools depth -q 20 -Q 20 -b data/resources/exonic_positions.bed {pathToBam}| gzip > {pathToDataset}/coveragePerExonPosition.txt.gz'
    
            if os.path.exists(pathToBam):
                if 'coveragePerExonPosition.txt.gz' not in os.listdir(pathToDataset):
                    subprocess.check_call(command, shell=True)
                    cmds.append(command)

# Number of parallel jobs = number of cores (or tweak as needed)
NCORES = 30   # or set to e.g. 8

def run_cmd(cmd):
    return subprocess.run(cmd, shell=True, executable="/bin/bash").returncode

# cmds = [...]  # your list of commands

results = {}
with ProcessPoolExecutor(max_workers=NCORES) as ex:
    futures = {ex.submit(run_cmd, cmd): cmd for cmd in cmds}
    for fut in as_completed(futures):
        cmd = futures[fut]
        rc = fut.result()
        results[cmd] = rc
        print(f"[{rc}] {cmd}")

# Check failures
failed = [c for c, rc in results.items() if rc != 0]
if failed:
    print("Some commands failed:", failed)

#%% Mapping of genomic positions (bed intersect)

##Make intronic bed file
introns_bed = "data/resources/intronic_positions.bed"
exons_bed = 'data/resources/exons_merged.bed'
intergenic_bed = "data/resources/intergenic_positions.bed"
genes_bed="data/resources/genes_merged.bed"

def freeze(obj): 
    #to be able to pickle a nested defaultdict
    if isinstance(obj, defaultdict):
        return {k: freeze(v) for k, v in obj.items()}
    return obj

if not os.path.exists(genes_bed):
    misc.make_gene_bed(gtfFile, out_bed = genes_bed)
    
#If the bed files do not exist, make them
if not os.path.exists(exons_bed):
    misc.make_exonic_bed(exons_bed)

if not os.path.exists(introns_bed):
    misc.make_intronic_bed(exons_bed, introns_bed, genes_bed)
    
if not os.path.exists(intergenic_bed):
    misc.make_intergenic_bed(intergenic_bed, genes_bed)


def get_counts(bam_file, bed_file=None):
    print (bam_file, bed_file)
    if bed_file:
        cmd = (
            f"samtools depth -q 20 -Q 20 -b {bed_file} {bam_file} | "
            "awk '{c++; d+=$3; if($3>=10) c10++} END{print c, d, c10+0}'"
        )
    else:
        cmd = (
            f"samtools depth -q 20 -Q 20 {bam_file}| "
            "awk '{pos_count++; depth_sum+=$3; if($3>=10) pos_ge10++} "
            "END{print pos_count, depth_sum, (pos_ge10+0)}'"
        )

    out = subprocess.check_output(cmd, shell=True, text=True).strip()
    if out:
        pos_count, depth_sum, pos_min10 = map(int, out.split())
    else:
        pos_count, depth_sum, pos_min10 = 0, 0, 0

    return pos_count, depth_sum, pos_min10



def compute_one(key, key2, exons_bed, introns_bed, intergenic_bed):
    """
    Worker: loads stats_sample if exists; otherwise computes and writes it.
    Returns (key, key2, stats_sample).
    """
    stats_path = f"data/{key}_{key2}/stats_sample.pickle"
    print (key, key2)

    # Compute
    stats_sample = {
        'total_positions': 0,
        'total_positions_10': 0,
        'total_dp': 0,
        'intergenic_count': 0,
        'intergenic_count_10': 0,
        'intergenic_dp': 0,
        'exon_count': 0,
        'exon_count_10': 0,
        'exon_dp': 0,
        'intron_count': 0,
        'intron_count_10': 0,
        'intron_dp': 0
    }

    pathToDataset = f"data/{key}_{key2}"
    if key2 == "RNAseq":
        pathToBam = f"{pathToDataset}/STARaligner/Aligned_sorted.out.bam"
    else:
        pathToBam = f"{pathToDataset}/bwa/Aligned_sorted.bam"

    bed_files = {
        "exon": exons_bed,
        "intron": introns_bed,
        "intergenic": intergenic_bed
    }

    # Total
    stats_sample['total_positions'], stats_sample['total_dp'], stats_sample['total_positions_10'] = get_counts(pathToBam)

    # Per region
    for region, bed in bed_files.items():
        count, dp, count10 = get_counts(pathToBam, bed)
        stats_sample[f"{region}_count"] = count
        stats_sample[f"{region}_dp"] = dp
        stats_sample[f"{region}_count_10"] = count10

    # Write per-sample file
    os.makedirs(os.path.dirname(stats_path), exist_ok=True)
    with open(stats_path, "wb") as f:
        pickle.dump(stats_sample, f)

    return (key, key2, stats_sample)


print("Generating summary stats for intronic/exonic/intergenic overlap...")

# Build jobs
jobs = [(key, key2) for key in datasets for key2 in methods]

max_workers = min(16, os.cpu_count() or 1)

summary_stats = defaultdict(lambda: defaultdict())

with ProcessPoolExecutor(max_workers=max_workers) as ex:
    futures = [
        ex.submit(compute_one, key, key2, exons_bed, introns_bed, intergenic_bed)
        for key, key2 in jobs
    ]

    for fut in tqdm.tqdm(as_completed(futures), total=len(futures)):
        try:
            key, key2, stats_sample = fut.result()
            summary_stats[(key, key2)] = stats_sample
        except Exception as e:
            # Keep going, but record the failure
            print("FAILED:", e)

# Write the global summary once (in parent process)
with open("results/summary_stats_allpositions.pkl", "wb") as f: 
    pickle.dump(freeze(summary_stats), f)
print(summary_stats)


#%% make summary stats 

dictbarplot = defaultdict(lambda: defaultdict())

#Read summary stats
with open("results/summary_stats_allpositions.pkl", 'rb') as handle:
        summary_stats = pickle.load(handle)
print (summary_stats)

for method in methods:
    dictbarplot[method] = {'intergenic':0, 
                        'exonic': 0,
                        'intronic':0,
                        'datasets':0}
    
for method in methods:
    dictbarplot[method].update({
        'intergenic_ss': 0,
        'exonic_ss': 0,
        'intronic_ss': 0
    })
        

for key in tqdm.tqdm(datasets):
        for key2 in methods:
            if (key, key2) in summary_stats.keys():
                dictbarplot[key2]['intergenic'] = dictbarplot[key2]['intergenic'] +summary_stats[(key, key2)]['intergenic_count_10']
                dictbarplot[key2]['exonic'] = dictbarplot[key2]['exonic']+ summary_stats[(key, key2)]['exon_count_10']
                dictbarplot[key2]['intronic'] = dictbarplot[key2]['intronic']+ summary_stats[(key, key2)]['intron_count_10']
                dictbarplot[key2]['datasets'] = dictbarplot[key2]['datasets'] + 1
                
                # ADD: pull values once to reuse
                inter = summary_stats[(key, key2)]['intergenic_count_10']
                exo   = summary_stats[(key, key2)]['exon_count_10']
                intr  = summary_stats[(key, key2)]['intron_count_10']
                
                
                # ADD: sums of squares for SD
                dictbarplot[key2]['intergenic_ss'] += inter * inter
                dictbarplot[key2]['exonic_ss']     += exo * exo
                dictbarplot[key2]['intronic_ss']   += intr * intr
            else:
                print ('No stats for', key, key2)



#Normalize counts per no of datasets
normalized = {}

for method, counts in dictbarplot.items():
    n_datasets = counts['datasets']
    print (method, n_datasets)
    normalized[method] = {
        'intergenic': counts['intergenic'] / n_datasets,
        'exonic': counts['exonic'] / n_datasets,
        'intronic': counts['intronic'] / n_datasets,
    }


intergenic = [normalized[m]['intergenic'] for m in methods]
exonic = [normalized[m]['exonic'] for m in methods]
intronic = [normalized[m]['intronic'] for m in methods]

# ADD: compute sample SD from sums (unbiased, ddof=1)
def _sd_from_sums(sum_, sumsq_, n):
    if n > 1:
        mean = sum_ / n
        var = (sumsq_ - n * (mean ** 2)) / (n - 1)
        return float(np.sqrt(max(var, 0.0)))
    return 0.0

# SD dict (parallel to 'normalized')
stdev = {}
for method, counts in dictbarplot.items():
    n = counts['datasets']
    stdev[method] = {
        'intergenic': _sd_from_sums(counts['intergenic'], counts['intergenic_ss'], n),
        'exonic':     _sd_from_sums(counts['exonic'],     counts['exonic_ss'],     n),
        'intronic':   _sd_from_sums(counts['intronic'],   counts['intronic_ss'],   n),
    }

# ADD: arrays for yerr
intergenic_sd = [stdev[m]['intergenic'] for m in methods]
exonic_sd     = [stdev[m]['exonic']     for m in methods]
intronic_sd   = [stdev[m]['intronic']   for m in methods]


#%% COVERAGE MAPPING >=10 WITH CUT AXIS AND PIE CHARTS plot - for all 3 sequencing methods


spacing_factor =1  
x = np.arange(len(methods)) * spacing_factor
bar_width = 0.25


# Make space above error bars + labels
ymax = max(
    max(np.array(exonic) + np.array(exonic_sd)),
    max(np.array(intronic) + np.array(intronic_sd)),
    max(np.array(intergenic) + np.array(intergenic_sd)),
)


# ---- Define break limits ----
break_low, break_high = 120_000_000, 500_000_000

fig, axes = plt.subplot_mosaic(
    [
        ["top", "top", "top"],      # top spans all 3 columns
        ["mid", "mid", "mid"],      # middle spans all 3 columns
        ["b1", "b2", "b3"]          # bottom split into 3
    ],
    figsize=(9, 5),
    gridspec_kw={"height_ratios":[1, 1.5, 1], "hspace": 0.15}
)

ax_top    = axes["top"]
ax_bottom = axes["mid"]
ax_p1     = axes["b1"]
ax_p2     = axes["b2"]
ax_p3     = axes["b3"]

# ---- helper to draw bars in an axis ----
def draw_bars(ax):
    ax.bar(x - 1.5 * bar_width, exonic, width=bar_width,
           label='Exonic', color=base_colors.get('Exonic', 'gray'),
           yerr=exonic_sd, capsize=4, error_kw=dict(ecolor='grey', lw=1.5))
    ax.bar(x - 0.5 * bar_width, intronic, width=bar_width,
           label='Intronic', color=base_colors.get('Intronic', 'gray'),
           yerr=intronic_sd, capsize=4, error_kw=dict(ecolor='grey', lw=1.5))
    ax.bar(x + 0.5 * bar_width, intergenic, width=bar_width,
           label='Outside genes', color=base_colors.get('Intergenic', 'gray'),
           yerr=intergenic_sd, capsize=4, error_kw=dict(ecolor='grey', lw=1.5))

# ---- draw both panels ----
draw_bars(ax_bottom)
draw_bars(ax_top)

# ---- set y-limits ----
ax_bottom.set_ylim(0, break_low)
ax_top.set_ylim(break_high, ymax * 1.2)

# ---- add the diagonal break marks ----
d = 0.01  # size of diagonal lines
kwargs = dict(color='k', clip_on=False, transform=ax_top.transAxes)
ax_top.plot((-d, +d), (-d, +d), **kwargs)        # left diagonal

kwargs.update(transform=ax_bottom.transAxes)
ax_bottom.plot((-d, +d), (1 - d, 1 + d), **kwargs)

# Remove bottom border (spine) of the top plot
ax_top.spines['bottom'].set_visible(False)

# Remove top border (spine) of the bottom plot
ax_bottom.spines['top'].set_visible(False)

# ---- tidy up axes ----
ax_bottom.set_xticks(x-0.15)
ax_top.tick_params(axis='x', which='both', bottom=False, top=False, labelbottom=False)
ax_bottom.set_xticklabels(methods, fontsize=15)
fig.text(0.03, 0.5, 'Avg. covered positions ≥10 reads',
         va='center', rotation='vertical', fontsize=15)

for ax in (ax_top, ax_bottom):
    ax.tick_params(axis='y', labelsize=14)

ax_top.legend(
    fontsize=15, frameon=False, loc='center right',
    bbox_to_anchor=(1.0, 0.3)
)


# Ensure both axes use same scaling and scientific notation
ax_top.ticklabel_format(axis='y', style='sci', scilimits=(6, 6))
ax_bottom.yaxis.get_offset_text().set_visible(False)  # hide automatic 1e8

# Get one axis to generate the exponent text
ax_bottom.ticklabel_format(axis='y', style='sci', scilimits=(6, 6))
offset_text = ax_top.yaxis.get_offset_text().get_text()

# Manually draw it once on top
ax_top.text(0, 0.5, offset_text,
            transform=ax_top.transAxes, fontsize=14, va='bottom')


pie_axes = [ax_p1, ax_p2, ax_p3]



for i, axp in enumerate(pie_axes):
    # Move the pie axis a bit downward
    pos = axp.get_position()
    new_pos = [
        pos.x0,
        pos.y0 - 0.05,   # shift downward (tune this value)
        pos.width,
        pos.height
    ]
    axp.set_position(new_pos)
    # Values for this method
    vals = np.array([exonic[i], intronic[i], intergenic[i]])
    fracs = vals / vals.sum()

    def pct(val):
        return f"{val:.1f}%"
    
    axp.pie(
        fracs,
        colors=[
            base_colors['Exonic'],
            base_colors['Intronic'],
            base_colors['Intergenic']
        ],
        labels=None,
        autopct=pct,
        pctdistance=1.1,   # push labels slightly outside
        startangle=90,
        radius=1,
        textprops={'fontsize': 15}
    )
    # Make pie axis minimal (no ticks, no spines)
    axp.set_xticks([])
    axp.set_yticks([])
    for spine in axp.spines.values():
        spine.set_visible(False)


plt.rcParams['svg.fonttype'] = 'none'
plt.savefig('results/plots/paper/FigS4A.svg')
plt.show()

#%% exomeseq and rnaseq only


# ---- keep only exomeSeq and RNAseq (in this order) ----
selected_methods = ["exomeSeq", "RNAseq"]
selected_idx = [methods.index(m) for m in selected_methods]

methods_plot = [methods[i] for i in selected_idx]
exonic_plot = [exonic[i] for i in selected_idx]
intronic_plot = [intronic[i] for i in selected_idx]
intergenic_plot = [intergenic[i] for i in selected_idx]

exonic_sd_plot = [exonic_sd[i] for i in selected_idx]
intronic_sd_plot = [intronic_sd[i] for i in selected_idx]
intergenic_sd_plot = [intergenic_sd[i] for i in selected_idx]


spacing_factor = 1
x = np.arange(len(methods_plot)) * spacing_factor
bar_width = 0.25

# ---- single axis max ----
ymax = max(
    max(np.array(exonic_plot) + np.array(exonic_sd_plot)),
    max(np.array(intronic_plot) + np.array(intronic_sd_plot)),
    max(np.array(intergenic_plot) + np.array(intergenic_sd_plot)),
)

# ---- layout (no broken axis) ----
fig, axes = plt.subplot_mosaic(
    [
        ["main", "main"],
        ["b1", "b2"]
    ],
    figsize=(7, 5),
    gridspec_kw={"height_ratios": [2, 1], "hspace": 0.2}
)

ax_main = axes["main"]
ax_p1   = axes["b1"]
ax_p2   = axes["b2"]

# ---- bar plot ----
ax_main.bar(
    x - 1.5 * bar_width, exonic_plot, width=bar_width,
    label='Exonic', color=base_colors.get('Exonic', 'gray'),
    yerr=exonic_sd_plot, capsize=4,
    error_kw=dict(ecolor='grey', lw=1.5)
)
ax_main.bar(
    x - 0.5 * bar_width, intronic_plot, width=bar_width,
    label='Intronic', color=base_colors.get('Intronic', 'gray'),
    yerr=intronic_sd_plot, capsize=4,
    error_kw=dict(ecolor='grey', lw=1.5)
)
ax_main.bar(
    x + 0.5 * bar_width, intergenic_plot, width=bar_width,
    label='Outside genes', color=base_colors.get('Intergenic', 'gray'),
    yerr=intergenic_sd_plot, capsize=4,
    error_kw=dict(ecolor='grey', lw=1.5)
)

ax_main.set_ylim(0, ymax * 1.2)

# ---- axes formatting ----
ax_main.set_xticks(x - 0.15)
ax_main.set_xticklabels(methods_plot, fontsize=15)

fig.text(
    0.03, 0.5, 'Avg. covered positions ≥10 reads',
    va='center', rotation='vertical', fontsize=15
)

ax_main.tick_params(axis='y', labelsize=14)

ax_main.legend(
    fontsize=15, frameon=False, loc='upper right'
)

# ---- scientific notation ----
ax_main.ticklabel_format(axis='y', style='sci', scilimits=(6, 6))

# ---- pies ----
pie_axes = [ax_p1, ax_p2]

for i, axp in enumerate(pie_axes):
    pos = axp.get_position()
    new_pos = [
        pos.x0,
        pos.y0 - 0.05,
        pos.width,
        pos.height
    ]
    axp.set_position(new_pos)

    vals = np.array([exonic_plot[i], intronic_plot[i], intergenic_plot[i]])
    fracs = vals / vals.sum()

    def pct(val):
        return f"{val:.1f}%"

    axp.pie(
        fracs,
        colors=[
            base_colors['Exonic'],
            base_colors['Intronic'],
            base_colors['Intergenic']
        ],
        labels=None,
        autopct=pct,
        pctdistance=1.1,
        startangle=90,
        radius=1,
        textprops={'fontsize': 15}
    )

    axp.set_xticks([])
    axp.set_yticks([])
    for spine in axp.spines.values():
        spine.set_visible(False)

plt.rcParams['svg.fonttype'] = 'none'
plt.savefig('results/plots/paper/FigS5B.svg')
plt.show()

#%% JITTER PLOTS OF GENE ELEMENT COVERAGE
# --- build per-dataset long table from summary_stats ---
rows = []
missing = []
for key in datasets:
    for method in methods:
        tup = (key, method)
        if tup in summary_stats:
            ss = summary_stats[tup]
            rows.extend([
                {"Dataset": key, "Method": method, "Category": "Exonic",     "Count": ss["exon_count_10"]},
                {"Dataset": key, "Method": method, "Category": "Intronic",   "Count": ss["intron_count_10"]},
                {"Dataset": key, "Method": method, "Category": "Intergenic", "Count": ss["intergenic_count_10"]},
            ])
        else:
            missing.append(tup)

df_long = pd.DataFrame(rows)

# --- palette from your base colors ---
cat_palette = {
    "Exonic":     base_colors.get("Exonic", "#8FD1BC"),
    "Intronic":   base_colors.get("Intronic", "#AFA4CD"),
    "Intergenic": base_colors.get("Intergenic", "#FBB463"),
}

order_cats = ["Exonic", "Intronic", "Intergenic"]  
order_methods = list(methods)                         #

# color per category (from your palette)
cat_palette = {
    "Exonic":     base_colors.get("Exonic", "#8FD1BC"),
    "Intronic":   base_colors.get("Intronic", "#AFA4CD"),
    "Intergenic": base_colors.get("Intergenic", "#FBB463"),
}
mt_thousands = FuncFormatter(lambda x, pos: f"{x:,.0f}")

sns.set(style="whitegrid", font_scale=1.2)
fig, axes = plt.subplots(len(order_methods), len(order_cats),
                         figsize=(12, 10), sharex=False, sharey=False)
axes = np.atleast_2d(axes)

for i, meth in enumerate(order_methods):
    # 1) row-wide range (robust)
    m = df_long.loc[df_long["Method"] == meth, "Count"]
    

    for j, cat in enumerate(order_cats):
        ax  = axes[i, j]
        sub = df_long[(df_long["Method"] == meth) & (df_long["Category"] == cat)].copy()
        if sub.empty:
            ax.set_visible(False); continue

        # jitter + mean marker
        sub["x"] = 0
        sns.stripplot(data=sub, x="x", y="Count",
                      jitter=0.25, size=10, alpha=0.9,
                      color=cat_palette.get(cat, "gray"), ax=ax)
        ax.scatter([0], [sub["Count"].mean()], marker="s", s=60,
                   color=cat_palette.get(cat, "gray"), edgecolor="black", zorder=3)

        ax.set_xlabel(""); ax.set_xticks([])
        if j == 0:
            ax.set_ylabel(f"{meth}\nCovered positions\n ≥10 reads", fontsize=16)
        else:
            ax.set_ylabel("")
        ax.set_title(cat, fontsize=16)
plt.rcParams['svg.fonttype'] = 'none'
plt.tight_layout()
plt.savefig('results/plots/FigS4B.svg')
plt.show()


#%% ##Make coverage subsets for the distribution plot
for key in tqdm.tqdm(datasets):

        for method in methods:
            if os.path.exists(f"data/{key}_{method}"):

                if 'coveragePerPositionSubset.csv.gz' not in os.listdir (f"data/{key}_{method}"):
                    
                    command = f"zcat data/{key}_{method}/coveragePerPosition.txt.gz | awk 'BEGIN {{srand()}} !/^$/ {{ if (rand() <= 0.01) print }}' | gzip > data/{key}_{method}/coveragePerPositionSubset.csv.gz"
                    subprocess.check_call(command, shell=True)
                    
 
## COVERAGE DISTRIBUTION PLOT: ALL POSITIONS AND MIN 10 DP
combined_data = {}

for method in methods:  
    series_list = []  # collect all dfs for this method

    for key in tqdm.tqdm(datasets):
        df = pd.read_csv(
            f"data/{key}_{method}/coveragePerPositionSubset.csv.gz",
            compression="gzip",
            sep="\t",
            header=None,
        )
        series_list.append(df[2])

    # concatenate all Series vertically into one big Series
    combined_data[method] = pd.concat(series_list, ignore_index=True)
        
        
for method in methods:
    combined_data[method] = combined_data[method].sample(random_state= 42, frac = 0.1).reset_index(drop=True)
del df

   
base_colors = {
    'WGS': '#6D91CB',
    'exomeSeq': '#F37B8F',
    'RNAseq': '#1BB1AA'
}

# Setup figure and subplots (two rows, each with two x-panels for broken x-axis)
sns.set(style="white", font_scale=1.2)
fig, axs = plt.subplots(2, 2, figsize=(6, 4), sharey='row', gridspec_kw={'width_ratios': [3, 1], 'hspace': 0.05, 'wspace': 0.15 })

ax1_left, ax1_right = axs[0]
ax2_left, ax2_right = axs[1]

# Plot ranges
xlim_left = (-10, 100)
xlim_right = (240,250)
plt.subplots_adjust(left=0.1) 

for key2, dp_values in tqdm.tqdm(combined_data.items()):
    # 99th percentile threshold
    threshold = dp_values.quantile(0.99)
    filtered = dp_values[dp_values <= threshold]
    filtered_2 = dp_values[(dp_values <= threshold) & (dp_values >= 10)]

    color = base_colors.get(key2, 'gray')
    bw = 1.7

    # KDE on full filtered values
    sns.kdeplot(filtered, ax=ax1_left, label=key2, linewidth=2, color=color)
    sns.kdeplot(filtered, ax=ax1_right, linewidth=2, color=color)

    # KDE on filtered_2
    sns.kdeplot(filtered_2, ax=ax2_left, linewidth=2.5, color=color, bw_adjust=1.7 if key2 == 'RNAseq' else bw)
    sns.kdeplot(filtered_2, ax=ax2_right, linewidth=2.5, color=color, bw_adjust=bw)

# Set x-limits
# --- consistent x-limits per column (top & bottom aligned) ---
# --- align bottom-left left edge with x=10 of top-left ---
xmin, xmax = -10, 100              # top-left limits
x_break    = 10                    # where you want the bottom-left to start

frac = (x_break - xmin) / (xmax - xmin)   # fraction across the top-left axis

# positions in figure coordinates
pos_top_left  = ax1_left.get_position()
pos_bot_left  = ax2_left.get_position()

# shift bottom-left axis so its left edge is at the x=10 position of the top-left
new_x0   = pos_top_left.x0 + pos_top_left.width * frac
new_w    = pos_top_left.width * (1 - frac)
ax2_left.set_position([new_x0, pos_bot_left.y0, new_w, pos_bot_left.height])
# top row
ax1_left.set_xlim(-10, 100)
ax1_right.set_xlim(240, 250)

# bottom row
ax2_left.set_xlim(10, 100)     # data range [10..100], but now *aligned* to top-left's x=10
ax2_right.set_xlim(240, 250)
ax1_left.set_xticks(range(-10, 101, 20))
ax2_left.set_xticks(range(10, 101, 20))
ax1_right.set_xticks([240, 245, 250])
ax2_right.set_xticks([240, 245, 250])

# Turn off x-axis ticks and labels for top row

ax1_left.tick_params(labelbottom=False, bottom=False)
ax1_right.tick_params(labelbottom=False, bottom=False)
ax1_right.spines['left'].set_visible(False)
ax2_right.spines['left'].set_visible(False)


def break_axis(ax_left, ax_right):
    # Hide connecting spines between panels
    ax_left.spines['right'].set_visible(False)
    ax_right.spines['left'].set_visible(False)

    # Keep ticks only on outer edges
    ax_left.yaxis.tick_left()
    ax_right.yaxis.tick_right()

    # 4 Remove y-axis ticks/labels from the right panel
    ax_right.tick_params(labelleft=False, left=False)

    d = .01  # smaller diagonal offset
    kwargs_left = dict(transform=ax_left.transAxes, color='k', clip_on=False)
    kwargs_right = dict(transform=ax_right.transAxes, color='k', clip_on=False)

    # Bottom-left diagonal line
    ax_left.plot((1 - d, 1 + d), (-d, +d), **kwargs_left)

    # Bottom-right diagonal line
    ax_right.plot((-d, +d), (-d, +d), **kwargs_right)


break_axis(ax1_left, ax1_right)
break_axis(ax2_left, ax2_right)

# Labels
ax1_left.set_ylabel("")
ax2_left.set_ylabel("")
fig.text(-0.021, 0.45, 'Density', va='center', rotation='vertical', fontsize=14)
fig.text(0.33, 0, 'Reads at Genomic Position', va='center', rotation='horizontal', fontsize=14)
ax1_left.set_xlabel("")
ax1_right.set_xlabel("")
ax2_left.set_xlabel("")
ax2_right.set_xlabel("")    

#threshold at DP = 10

ax1_left.axvline(x=10, linestyle=':', color='darkred', linewidth=1.5)

fig.text(0.5, 0.45, 'Subset with >=10 reads', va='center', rotation='horizontal', fontsize=14)


# Shared legend
handles, labels = ax1_left.get_legend_handles_labels()
ax1_right.legend(
    handles, labels,
    loc='upper right',       # Places it in the top-right corner inside the axes
    fontsize=14,
    frameon=False
)
plt.rcParams['svg.fonttype'] = 'none'
fig.savefig("results/plots/FigS2A.svg", bbox_inches="tight")

del combined_data


#%% BARCHART all EXONs COVERAGE OF MIN 10 READS 

command = """ awk '{for (i=$2+1; i<=$3; i++) print $1"\t"i}' \
  data/resources/exonic_positions.bed | gzip > data/resources/all_exon_positions.txt.gz """

if "all_exon_positions.txt" not in os.listdir('data/resources'):
    print ('Making exon position text file...')
    subprocess.check_call(command, shell= True)


#Unique exonic positions

cmd = (
    "LC_ALL=C sort -k1,1 -k2,2n data/resources/exonic_positions.bed "
    "| bedtools merge -i - "
    "| awk '{s += $3 - $2} END {print s}'"
)

total_exonic_positions = int(subprocess.check_output(cmd, shell=True, executable="/bin/bash", text=True).strip())

print("Unique exonic positions:", total_exonic_positions)

# Loop over your datasets
  
method_values = defaultdict(list)
# Loop over datasets
for dataset in tqdm.tqdm(datasets):
    for key2 in methods:
        
        count = 0
        last_key = None
        with gzip.open(f"data/{dataset}_{key2}/coveragePerExonPosition.txt.gz", "rt") as f:
            for line in f:
                chrom, pos, dp = line.rstrip("\n").split("\t")
                if int(dp) >= 10:
                    key = (chrom, pos)
                    if key != last_key:   # avoid double-count if duplicates exist
                        count += 1
                        last_key = key

        percent_covered = (count / total_exonic_positions) * 100

        # Store replicate values
        method_values[key2].append(percent_covered)
        print ('finished', dataset, key2, '\n')


method_stats = {
    m: {"mean": np.mean(vals), "std": np.std(vals, ddof=1)}  # sample SD
    for m, vals in method_values.items()
}


## Plots with exon 

methods = list(method_stats.keys())
means = [method_stats[m]["mean"] for m in methods]
stds = [method_stats[m]["std"] for m in methods]

plt.figure(figsize=(7, len(methods) * 0.8))
colors = [base_colors.get(m, 'gray') for m in methods]

plt.barh(methods, means, xerr=stds, color=colors, capsize=5)  # <- error bars
plt.xlabel('% of known exonic positions covered by ≥10 reads', fontsize=14)
plt.yticks(fontsize=14)
plt.xticks(fontsize=14)
plt.xlim(0, 100)

# Show exact means
for i, v in enumerate(means):
   plt.text(v + stds[i], i, f"{v:.1f}%", va='center', fontsize=14)
plt.rcParams['svg.fonttype'] = 'none'
plt.tight_layout()
plt.savefig('results/plots/paper/exon_coverage_min10_barchart.svg')
plt.show()

#%% COUNT OVERLAP OF EXONIC POSITIONS BETWEEN SEQ METHODS PER DATASET

def read_positions(file_path):
    # Fast read; restrict columns & types
    return set(
        pd.read_csv(
            file_path,
            sep="\t",
            header=None,
            names=["chr", "pos", "DP"],
            usecols=[0,1,2],
            dtype={"chr": "category", "pos": "int32", "DP": "int32"},
            engine="c",
        ).query("DP >= 10")[["chr", "pos"]]
        .itertuples(index=False, name=None)
    )

def safe_pct(n, d):
    return (n / d * 100.0) if d else 0.0

# Ensure output folder exists
os.makedirs("results/pickles", exist_ok=True)

for key in tqdm.tqdm(datasets):
    if not os.path.exists(f"results/pickles/{key}_counts.pkl"):
        positions_by_method = {}
    
        for method in methods:
            file_path = f"data/{key}_{method}/coveragePerExonPosition.txt.gz"
            if not os.path.exists(file_path):
                print(f"Missing file: {file_path}")
                positions_by_method[method] = set()
                continue
            positions_by_method[method] = read_positions(file_path)
    
        # A=WGS, B=exomeSeq, C=RNAseq
        A = positions_by_method.get("WGS", set())
        B = positions_by_method.get("exomeSeq", set())
        C = positions_by_method.get("RNAseq", set())
    
        # Sizes
        lenA, lenB, lenC = len(A), len(B), len(C)
    
        # Intersections
        AB, AC, BC = A & B, A & C, B & C
        lenAB, lenAC, lenBC = len(AB), len(AC), len(BC)
        ABC = AB & C
        lenABC = len(ABC)
    
        # Only counts (via inclusion–exclusion)
        onlyA = lenA - lenAB - lenAC + lenABC
        onlyB = lenB - lenAB - lenBC + lenABC
        onlyC = lenC - lenAC - lenBC + lenABC
    
        AB_only = lenAB - lenABC
        AC_only = lenAC - lenABC
        BC_only = lenBC - lenABC
    
        # Counts payload
        counts_payload = {
            "rna_only": onlyC,
            "exome_only": onlyB,
            "wgs_only": onlyA,
            "rna_exome_only": BC_only,
            "rna_wgs_only": AC_only,
            "exome_wgs_only": AB_only,
            "shared_all": lenABC,
        }
    
        # Percent payload
        percent_payload = {
            "100": safe_pct(onlyC, lenC),
            "010": safe_pct(onlyB, lenB),
            "001": safe_pct(onlyA, lenA),
            "110": (safe_pct(BC_only, lenC), safe_pct(BC_only, lenB)),
            "101": (safe_pct(AC_only, lenC), safe_pct(AC_only, lenA)),
            "011": (safe_pct(AB_only, lenB), safe_pct(AB_only, lenA)),
            "111": (
                safe_pct(lenABC, lenC),
                safe_pct(lenABC, lenB),
                safe_pct(lenABC, lenA),
            ),
        }
    
        # Save under dataset name
        with open(f"results/pickles/{key}_counts.pkl", "wb") as f:
            pickle.dump(counts_payload, f, protocol=pickle.HIGHEST_PROTOCOL)
    
        with open(f"results/pickles/{key}_percents.pkl", "wb") as f:
            pickle.dump(percent_payload, f, protocol=pickle.HIGHEST_PROTOCOL)


# Plot overlap of exonic positions covered by min 10 reads
# Mean counts (for Venn areas)
def avg(vals): return np.mean(vals) if vals else 0
def avg_tuple(lst, i): return np.mean([x[i] for x in lst]) if lst else 0

# Folder where results are stored
folder_pickles = "results/pickles"

# Initialize combined dicts with empty lists
all_counts = {
    "rna_only": [],
    "exome_only": [],
    "wgs_only": [],
    "rna_exome_only": [],
    "rna_wgs_only": [],
    "exome_wgs_only": [],
    "shared_all": [],
}

percent_labels = {
    "100": [],
    "010": [],
    "001": [],
    "110": [],
    "101": [],
    "011": [],
    "111": [],
}

for key in datasets:
    counts_file = os.path.join(folder_pickles, f"{key}_counts.pkl")
    percents_file = os.path.join(folder_pickles, f"{key}_percents.pkl")

    if os.path.exists(counts_file):
        with open(counts_file, "rb") as f:
            counts = pickle.load(f)
        for k in all_counts:
            all_counts[k].append(counts[k])

    if os.path.exists(percents_file):
        with open(percents_file, "rb") as f:
            percents = pickle.load(f)
        for k in percent_labels:
            percent_labels[k].append(percents[k])
  

areas = {
    '100': avg(all_counts['rna_only']),
    '010': avg(all_counts['exome_only']),
    '001': avg(all_counts['wgs_only']),
    '110': avg(all_counts['rna_exome_only']),
    '101': avg(all_counts['rna_wgs_only']),
    '011': avg(all_counts['exome_wgs_only']),
    '111': avg(all_counts['shared_all'])
}



annotations = {
    '100': f"{avg(percent_labels['100']):.1f}% unique",
    '010': f"{avg(percent_labels['010']):.1f}% unique",
    '001': f"{avg(percent_labels['001']):.1f}% unique",
    '110': f"{avg_tuple(percent_labels['110'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['110'], 1):.1f}% ExomeSeq",
    '101': f"{avg_tuple(percent_labels['101'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['101'], 1):.1f}% WGS",
    '011': f"{avg_tuple(percent_labels['011'], 0):.1f}% ExomeSeq\n{avg_tuple(percent_labels['011'], 1):.1f}% WGS",
    '111': f"{avg_tuple(percent_labels['111'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['111'], 1):.1f}% ExomeSeq\n{avg_tuple(percent_labels['111'], 2):.1f}% WGS"
}


# Plot Venn3
plt.figure(figsize=(7, 7))
v = venn3(
    subsets=(areas['100'], areas['010'], areas['110'],
             areas['001'], areas['101'], areas['011'], areas['111']),
    set_labels=('RNAseq', 'ExomeSeq', 'WGS'),
    set_colors=['#1BB1AA', '#F37B8F', '#6D91CB'],
    alpha=0.8
)

# Add annotations
for region_id, text in annotations.items():
    label = v.get_label_by_id(region_id)
    if label:
        label.set_text(text)
        label.set_fontsize(20)

# Make outer labels bigger
for label in v.set_labels:
    if label:
        label.set_fontsize(23)

# subset labels (numbers inside)
v.get_label_by_id("101").set_position((-0.3, 0.2)) #rna, wgs
v.get_label_by_id("111").set_position((0, 0.03)) #all
v.get_label_by_id("011").set_position((0.3, 0.2)) #exome,wgs


for region_id in annotations.keys():
    patch = v.get_patch_by_id(region_id)
    if patch:
        facecolor = patch.get_facecolor()
        edgecolor = (facecolor[0], facecolor[1], facecolor[2], 1.0)  # full opacity
        patch.set_edgecolor('white'),
        patch.set_linewidth(2)

plt.rcParams['svg.fonttype'] = 'none'
#plt.title("Average Exonic Position Overlap (DP ≥ 10)")
plt.tight_layout()
plt.savefig('results/plots/FigS4G.svg', bbox_inches='tight')
plt.show()

#%% exonic position overlap only rnaseq, exomeseq
# Mean counts
def avg(vals):
    return np.mean(vals) if vals else 0

def avg_tuple(lst, i):
    return np.mean([x[i] for x in lst]) if lst else 0

# Folder where results are stored
folder_pickles = "results/pickles"

# Keep only RNAseq / ExomeSeq counts
all_counts = {
    "rna_only": [],
    "exome_only": [],
    "rna_exome_only": [],
}

percent_labels = {
    "10": [],   # RNA only
    "01": [],   # Exome only
    "11": [],   # shared RNA + Exome
}

for key in datasets:
    counts_file = os.path.join(folder_pickles, f"{key}_counts.pkl")
    percents_file = os.path.join(folder_pickles, f"{key}_percents.pkl")

    if os.path.exists(counts_file):
        with open(counts_file, "rb") as f:
            counts = pickle.load(f)

        all_counts["rna_only"].append(counts["rna_only"])
        all_counts["exome_only"].append(counts["exome_only"])
        all_counts["rna_exome_only"].append(counts["rna_exome_only"])

    if os.path.exists(percents_file):
        with open(percents_file, "rb") as f:
            percents = pickle.load(f)

        # map old venn3-style keys to venn2-style keys
        percent_labels["10"].append(percents["100"])
        percent_labels["01"].append(percents["010"])
        percent_labels["11"].append(percents["110"])

areas = {
    "10": avg(all_counts["rna_only"]),
    "01": avg(all_counts["exome_only"]),
    "11": avg(all_counts["rna_exome_only"]),
}

annotations = {
    "10": f"{avg(percent_labels['10']):.1f}% unique",
    "01": f"{avg(percent_labels['01']):.1f}% unique",
    "11": f"{avg_tuple(percent_labels['11'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['11'], 1):.1f}% ExomeSeq",
}

# Plot Venn2
plt.figure(figsize=(7, 7))
v = venn2(
    subsets=(areas["10"], areas["01"], areas["11"]),
    set_labels=("RNAseq", "ExomeSeq"),
    set_colors=["#1BB1AA", "#F37B8F"],
    alpha=0.8
)

# Add annotations
for region_id, text in annotations.items():
    label = v.get_label_by_id(region_id)
    if label:
        label.set_text(text)
        label.set_fontsize(20)

# Make outer labels bigger
for label in v.set_labels:
    if label:
        label.set_fontsize(23)

# Optional: tweak shared label position
if v.get_label_by_id("11"):
    v.get_label_by_id("11").set_position((0, 0))

# Style patches
for region_id in annotations.keys():
    patch = v.get_patch_by_id(region_id)
    if patch:
        patch.set_edgecolor("white")
        patch.set_linewidth(2)

plt.rcParams["svg.fonttype"] = "none"
plt.tight_layout()
plt.savefig("results/plots/paper/FigS5D.svg", bbox_inches="tight")
plt.show()



#%% CALCULATE EXONIC PANEL COVERAGE FROM BED
BED_TARGETS = "data/resources/S07604624_Regions.bed" 
#Target region hg38 BED for Agilent SureSelect Human All Exon V6 + UTRs
#Download from https://earray.chem.agilent.com/suredesign/ with account

cmd_total = (
    f"LC_ALL=C sort -k1,1 -k2,2n {BED_TARGETS} "
    "| bedtools merge -i - "
    "| awk '{s += $3 - $2} END {print s}'"
)

total_target_positions = int(subprocess.check_output(
    cmd_total, shell=True, executable="/bin/bash", text=True
).strip())

print("Total unique target positions:", total_target_positions)


def compute_target_percent_min10(cov_file, bed_path=BED_TARGETS, total_targets=None):
    """
    cov_file: data/{dataset}_{method}/coveragePerPosition.txt.gz
              (chrom, pos, depth)
    bed_path: BED file with target regions
    total_targets: total number of unique target bases (int)

    Returns: percentage of target bases with depth >=10
    """
    if total_targets is None:
        raise ValueError("total_targets must be provided")

    cmd = (
        f"zcat {cov_file} "
        # keep only positions with depth >=10, convert to BED-like (1bp)
        "| awk '$3 >= 10 {print $1\"\\t\"$2-1\"\\t\"$2}' "
        # keep only those positions that overlap targets; -u to avoid duplicates
        f"| bedtools intersect -a stdin -b {bed_path} -u "
        # count how many positions remain
        "| wc -l"
    )

    out = subprocess.check_output(
        cmd, shell=True, executable="/bin/bash", text=True
    )
    n_covered = int(out.strip())

    percent_covered = (n_covered / total_targets) * 100.0
    
    return percent_covered


records = []   # will hold rows for the dataframe

for dataset in tqdm.tqdm(datasets):
    for method in methods:
        print (dataset, method)
        cov_file = f"data/{dataset}_{method}/coveragePerPosition.txt.gz"
        if os.path.exists(cov_file):
            pct_cov = compute_target_percent_min10(
                cov_file,
                bed_path=BED_TARGETS,
                total_targets=total_target_positions
            )

            # Append row
            records.append({
                "dataset": dataset,
                "method": method,
                "pct_target_covered_10x": pct_cov
            })


df_cov = pd.DataFrame(records)

method_stats = (
    df_cov.groupby("method")["pct_target_covered_10x"]
    .agg(["mean", "std"])
    .to_dict("index")
)

## Plot

methods = ['WGS', 'exomeSeq','RNAseq' ]
means = [method_stats[m]["mean"] for m in methods]
stds = [method_stats[m]["std"] for m in methods]
sns.set_style("white")
plt.figure(figsize=(7, len(methods) * 0.8))
colors = [base_colors.get(m, 'gray') for m in methods]

plt.barh(methods, means, xerr=stds, color=colors, capsize=5)  # <- error bars
plt.xlabel('% of exomeSeq target positions covered by ≥10 reads', fontsize=14)
plt.yticks(fontsize=14)
plt.xticks(fontsize=14)
plt.xlim(0, 100)

# Show exact means
for i, v in enumerate(means):
   plt.text(v + stds[i], i, f"{v:.1f}%", va='center', fontsize=14)

plt.tight_layout()
plt.rcParams['svg.fonttype'] = 'none'
plt.savefig('results/plots/FigS4D.svg')
plt.show()


#%% COVERAGE EXONS FROM REFSEQ


# --- 1) build the three gene lists from gtfDict ---
def get_biotype(g):
    return gtfDict[g].get('gene', {}).get('gene_biotype', 'unknown').lower()

all_genes = list(gtfDict.keys())

protein_coding_genes = [g for g in all_genes if get_biotype(g) == 'protein_coding']
lncrna_genes         = [g for g in all_genes if 'lncrna' in get_biotype(g)]
pseudogene_genes     = [g for g in all_genes if 'pseudogene' in get_biotype(g)]

cat_to_genes = {
    'protein_coding': protein_coding_genes,
    'lncRNA': lncrna_genes,
    'pseudogene': pseudogene_genes,
}

# --- 2) load 'total' once (all genes), then subset per category ---
total_all = pd.read_csv(
    "data/resources/gene_total_exon_positions.txt", sep="\t",
    header=None, names=["Gene", "Total"]
)

#%% Pie of gene types
# 1) collect biotypes (fallback to "unknown" if missing)
biotypes = [
    g.get('gene', {}).get('gene_biotype', 'unknown')
    for g in gtfDict.values()
]

# (optional) if there are many categories, keep top K and group the rest
K = 8
counts = Counter(biotypes)

if len(counts) > K:
    top = counts.most_common(K)              # list of (key, count)
    top_dict = dict(top)
    other_sum = sum(c for k, c in counts.items() if k not in top_dict)

    merged = top_dict.copy()
    if other_sum:
        merged['other'] = other_sum

    counts = Counter(merged)


# order by size desc
labels, sizes = zip(*sorted(counts.items(), key=lambda kv: kv[1], reverse=True))
labels = list(labels); sizes = np.array(sizes)
total = sizes.sum()
percents = (sizes / total * 100)

# ---- colors: seaborn Accent palette ----
palette = sns.color_palette("Accent", n_colors=len(labels))
colors = palette

# ---- plot without labels on wedges ----
fig, ax = plt.subplots(figsize=(4, 5))
autop = lambda p: f"{p:.1f}%" if p >= 5 else ""   # <-- HERE

wedges, texts, autotexts  = ax.pie(
    sizes,
    labels=None,            # <- no labels on pie
    colors=colors,
    startangle=90,
    autopct=autop,    
    explode=tuple(0.06 if s == sizes.max() else 0.03 for s in sizes),
    wedgeprops=dict(edgecolor="white", linewidth=1),
)
ax.axis('equal')
#ax.set_title('Genes by biotype', fontsize=16)

for t in autotexts:
    t.set_fontsize(20)
    
    
legend_labels = [f"{lab} — {cnt:,} genes ({p:.1f}%)"
                 for lab, cnt, p in zip(labels, sizes, percents)]

handles = [
    Line2D([0],[0], marker='o', linestyle='',
           markerfacecolor=col, markeredgecolor='white',
           markersize=12, label=lbl)
    for col, lbl in zip(colors, legend_labels)
]

fig.legend(handles=handles, loc='center left', bbox_to_anchor=(1.02, 0.5),
           frameon=False, fontsize=20, handlelength=1)
plt.rcParams["svg.fonttype"] = "none"
plt.savefig('results/plots/FigS4E_pie', bbox_inches='tight')
plt.show()

#%% BARCHART EXON % COVERAGE PER BIOTYPE

#MAP EXON POSITION TO BIOTYPE
pos2biotype = {}

for gene_name, gene_dict in tqdm.tqdm(gtfDict.items()):
    biotype = gene_dict['gene'].get('gene_biotype', 'unknown')
    for key, feat in gene_dict.items():
        if not key.startswith("exon_"):
            continue
        chrom = feat["seqname"]
        start = int(feat["start"])
        end = int(feat["end"])
        for pos in range(start, end + 1):
            key_pos = (chrom, str(pos))  # pos is a string in your coverage files
            # if positions can belong to multiple biotypes, decide a rule here
            pos2biotype.setdefault(key_pos, biotype)

#Unique exonic positions

cmd = (
    "LC_ALL=C sort -k1,1 -k2,2n data/resources/exonic_positions.bed "
    "| bedtools merge -i - "
    "| awk '{s += $3 - $2} END {print s}'"
)

total_exonic_positions = int(subprocess.check_output(
    cmd, shell=True, executable="/bin/bash", text=True
).strip())

print("Unique exonic positions:", total_exonic_positions)

## GET THE NUMBERS
COV_THRESHOLD = 10

method_values = defaultdict(list)  # same as before: % covered per dataset
# new: per-method, per-biotype fractions across datasets
method_biotype_fracs = defaultdict(lambda: defaultdict(list))

for dataset in tqdm.tqdm(datasets):
    for key2 in methods:      # e.g. 'WGS', 'exomeSeq', 'RNAseq'
        count_total = 0
        biotype_counts = Counter()
        last_key = None

        cov_path = f"data/{dataset}_{key2}/coveragePerExonPosition.txt.gz"
        with gzip.open(cov_path, "rt") as f:
            for line in f:
                chrom, pos, dp = line.rstrip("\n").split("\t")
                if int(dp) >= COV_THRESHOLD:
                    key = (chrom, pos)
                    if key == last_key:   # avoid double-count
                        continue
                    last_key = key

                    count_total += 1

                    biotype = pos2biotype.get(key, "unknown")
                    biotype_counts[biotype] += 1

        # overall % of *all* exonic positions covered
        percent_covered = (count_total / total_exonic_positions) * 100
        method_values[key2].append(percent_covered)

        # within this dataset+method, fraction of covered positions by biotype
        if count_total > 0:
            for bt, c in biotype_counts.items():
                frac_bt = c / count_total   # between 0 and 1
                method_biotype_fracs[key2][bt].append(frac_bt)

        print("finished", dataset, key2, "\n")


# mean and SD of overall coverage (as before)
method_stats = {
    m: {"mean": np.mean(vals), "std": np.std(vals, ddof=1)}
    for m, vals in method_values.items()
}

# mean fraction per biotype for each method
method_biotype_means = {
    m: {bt: np.mean(fracs) for bt, fracs in bt_dict.items()}
    for m, bt_dict in method_biotype_fracs.items()
}

### PLOT
##colors
biotypes = [
    g.get('gene', {}).get('gene_biotype', 'unknown')
    for g in gtfDict.values()
]

# (optional) if there are many categories, keep top K and group the rest
K = 7
counts = Counter(biotypes)

if len(counts) > K:
    top = counts.most_common(K)              # list of (key, count)
    top_dict = dict(top)
    other_sum = sum(c for k, c in counts.items() if k not in top_dict)

    merged = top_dict.copy()
    if other_sum:
        merged['other'] = other_sum

    counts = Counter(merged)

# order by size desc
labels, sizes = zip(*sorted(counts.items(), key=lambda kv: kv[1], reverse=True))
labels = list(labels); sizes = np.array(sizes)
total = sizes.sum()
percents = (sizes / total * 100)

# ---- colors: seaborn Accent palette ----
palette = sns.color_palette("Accent", n_colors=len(labels))
colors = palette

biotype2color = dict(zip(labels, colors))


methods = list(method_stats.keys())
means   = np.array([method_stats[m]["mean"] for m in methods])
stds    = np.array([method_stats[m]["std"]  for m in methods])

# sorted biotypes
all_biotypes = sorted(biotype2color.keys())

fig, ax = plt.subplots(figsize=(10, 0.8 * len(methods)))
y = np.arange(len(methods))

# ----------------------------
# stacked bars
# ----------------------------

for i, m in enumerate(methods):
    bt_fracs = method_biotype_means[m]
    fracs = np.array([bt_fracs.get(bt, 0) for bt in all_biotypes])
    fracs = fracs / fracs.sum() if fracs.sum() else fracs
    widths = fracs * means[i]

    left = 0
    for bt, w in zip(all_biotypes, widths):
        ax.barh(
            y[i], w, left=left,
            color=biotype2color[bt],
            edgecolor="white", linewidth=0.1, height=0.7
        )
        left += w
# ----------------------------
# errorbars
# ----------------------------
ax.errorbar(means, y, xerr=stds, fmt="none", color="black", capsize=5)

# labels etc.
ax.set_yticks(y)
ax.set_yticklabels(methods, fontsize=16)
ax.set_xlabel('% of known exonic positions covered by ≥10 reads', fontsize=16)
ax.set_xlim(0, 100)

# text values
for i, m in enumerate(methods):
    ax.text(means[i] + stds[i] + 1, y[i], f"{means[i]:.1f}%", va="center", fontsize=16)
handles = [
    Line2D(
        [0], [0],
        marker="s",
        linestyle="",
        markersize=14,
        markerfacecolor=biotype2color[bt],
        markeredgecolor="none",
        label=bt
    )
    for bt in all_biotypes
]

ax.legend(
    handles=handles,
    frameon=False,
    bbox_to_anchor=(1.02, 0.5),
    loc="center left",
    ncol=1,          # or 2 if many biotypes
    fontsize=16,
    title_fontsize=16,
    handletextpad=0.6,
    columnspacing=1.2
)
plt.rcParams["svg.fonttype"] = "none"
plt.savefig('results/plots/FigS4C.svg', bbox_inches = "tight")
plt.show()

#%% VENN overlap reference exons with target panel
# helper functions 
def switch_intervals (targets):
    # ensure integer cols
    targets[["start","end"]] = targets[["start","end"]].apply(pd.to_numeric, errors="coerce").astype("Int64")
    
    # mask inverted intervals
    m = targets["start"] > targets["end"]
    
    # swap start/end where inverted
    targets.loc[m, ["start","end"]] = targets.loc[m, ["end","start"]].to_numpy()
    
    return targets 


# ---- helpers ----
def load_bed(path, extra = False):
    
    if (extra):
        use_cols = [0,1,2,3]
        col_names = ["chrom","start","end", "extra"]
    else:
        use_cols = [0,1,2]
        col_names = ["chrom","start","end"]
        
    df = pd.read_csv(path, sep=r"\s+", header=None, comment="#", 
                     usecols=use_cols, names=col_names)
    # ensure numeric
    df["start"] = pd.to_numeric(df["start"], errors="coerce")
    df["end"]   = pd.to_numeric(df["end"],   errors="coerce")
    df = df.dropna().astype({"start":int,"end":int})
    df = switch_intervals(df)
    
    if extra:
        df['extra'] = df['extra'].astype('string').str.partition('|')[0]
    
    return df

def merge_intervals(df):
    out = []
    for chrom, g in df.sort_values(["chrom","start","end"]).groupby("chrom", sort=False):
        s = e = None
        for _, r in g.iterrows():
            if s is None:
                s, e = r.start, r.end
            elif r.start <= e:
                e = max(e, r.end)
            else:
                out.append((chrom, s, e))
                s, e = r.start, r.end
        if s is not None:
            out.append((chrom, s, e))
    return pd.DataFrame(out, columns=["chrom","start","end"])


def merge_intervals_optional_extra(df, extra_col="extra", mixed_label="mixed", join_labels=False):
    """
    Merge overlapping/adjacent intervals per chromosome.
    - If `extra_col` exists, propagate it:
        * if all inputs in a merged block share the same value -> keep it
        * otherwise -> `mixed_label` (or joined labels if join_labels=True)
    - If `extra_col` does not exist, it’s simply omitted from output.
    """
    if df.empty:
        return df.copy()

    cols = df.columns.tolist()
    has_extra = extra_col in df.columns

    gdf = df.copy()
    # ensure numeric starts/ends and fix inversions
    gdf[["start","end"]] = gdf[["start","end"]].apply(pd.to_numeric, errors="coerce")
    gdf = gdf.dropna(subset=["chrom","start","end"]).copy()
    inv = gdf["start"] > gdf["end"]
    if inv.any():
        gdf.loc[inv, ["start","end"]] = gdf.loc[inv, ["end","start"]].to_numpy()
    gdf = gdf[gdf["end"] > gdf["start"]].copy()

    sort_cols = ["chrom","start","end"] + ([extra_col] if has_extra else [])
    gdf = gdf.sort_values(sort_cols)

    out = []
    for chrom, grp in gdf.groupby("chrom", sort=False):
        s = e = None
        label_set = set() if has_extra else None

        for _, r in grp.iterrows():
            rs, re = int(r.start), int(r.end)
            lab = r[extra_col] if has_extra else None

            if s is None:
                s, e = rs, re
                if has_extra:
                    label_set = {lab}
                continue

            if rs <= e:  # overlap/adjacent -> extend
                e = max(e, re)
                if has_extra:
                    label_set.add(lab)
            else:
                if has_extra:
                    if join_labels:
                        lab_out = "|".join(sorted(str(x) for x in label_set))
                    else:
                        lab_out = (next(iter(label_set)) if len(label_set) == 1 else mixed_label)
                    out.append((chrom, s, e, lab_out))
                    label_set = {lab}
                else:
                    out.append((chrom, s, e))
                s, e = rs, re

        if s is not None:
            if has_extra:
                if join_labels:
                    lab_out = "|".join(sorted(str(x) for x in label_set))
                else:
                    lab_out = (next(iter(label_set)) if len(label_set) == 1 else mixed_label)
                out.append((chrom, s, e, lab_out))
            else:
                out.append((chrom, s, e))

    if has_extra:
        return pd.DataFrame(out, columns=["chrom","start","end",extra_col])
    else:
        return pd.DataFrame(out, columns=["chrom","start","end"])



def total_bp(df):
    return int((df["end"] - df["start"]).sum())

def intersect_bp(a, b):
    # two-pointer sweep per chromosome (expects merged, sorted)
    total = 0
    for chrom in sorted(set(a.chrom) & set(b.chrom)):
        A = a[a.chrom==chrom][["start","end"]].to_numpy()
        B = b[b.chrom==chrom][["start","end"]].to_numpy()
        i = j = 0
        while i < len(A) and j < len(B):
            s1, e1 = A[i]; s2, e2 = B[j]
            s = max(s1, s2); e = min(e1, e2)
            if e > s:
                total += (e - s)
            if e1 <= e2:
                i += 1
            else:
                j += 1
    return int(total)



def exon_annotation_from_gtf_dict(gtf_dict):
    rows = []
    for gene_name, features in gtf_dict.items():
        gene_info = features.get("gene")
        if gene_info is None:
            continue

        biotype = gene_info.get("gene_biotype", None)
        chrom_gene = gene_info.get("seqname")

        # loop over exon_* entries
        for key, feat in features.items():
            if not key.startswith("exon_"):
                continue

            chrom = feat.get("seqname", chrom_gene)
            start = int(feat["start"])
            end = int(feat["end"])

            rows.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "gene_name": gene_name,
                "gene_biotype": biotype,
            })

    exon_annot = pd.DataFrame(rows)
    return exon_annot

EXONS_BED = "data/resources/exons_merged.bed"
BED_TARGETS = "data/resources/S07604624_Regions.bed"

targets = merge_intervals_optional_extra(load_bed(BED_TARGETS, extra = True))
exons = merge_intervals(load_bed(EXONS_BED))

bp_targets = total_bp(targets)
bp_exons   = total_bp(exons)
bp_overlap = intersect_bp(targets, exons)

bp_only_targets = bp_targets - bp_overlap
bp_only_exons   = bp_exons   - bp_overlap


print(f"Targets bp: {bp_targets:,}")
print(f"Exons bp:   {bp_exons:,}")
print(f"Overlap bp: {bp_overlap:,}")

# ---- plot Venn (by bp) ----
fig, ax = plt.subplots(figsize=(5.2, 5))
v = venn2(subsets=(bp_only_targets, bp_only_exons, bp_overlap),
          set_labels=("ExomeSeq\nTargets", "Annotated\nExons"), 
          set_colors=('#B4B2EB', 'lightseagreen'),
          ax=ax)

# Optional: format labels as Mb with 1 decimal if large
def fmt(area_bp):
    if area_bp is None: return ""
    return f"{area_bp:,}"

for region in ("10","01","11"):
    lbl = v.get_label_by_id(region)
    if lbl: lbl.set_text(fmt(int(lbl.get_text())))
    v.get_patch_by_id(region).set_edgecolor("white")
    v.get_patch_by_id(region).set_linewidth(0.8)
    v.get_patch_by_id(region).set_alpha(0.8)

for text in v.subset_labels:
    if text:
        text.set_fontsize(16)

plt.tight_layout()
plt.rcParams["svg.fonttype"] = "none"
plt.savefig ('results/plots/FigS4A_venn.svg')
plt.show()

#%% What does the exome target panel map to

BED_TARGETS = "data/resources/S07604624_Regions.bed"
introns_bed = "data/resources/intronic_positions.bed"
exons_bed = "data/resources/exons_merged.bed"
intergenic_bed = "data/resources/intergenic_positions.bed"

def get_overlap_bp(a_bed, b_bed):
    """
    Use `bedtools intersect -wo` to compute total overlapping base pairs
    between a_bed and b_bed.
    """
    cmd = [
        "bedtools", "intersect",
        "-a", a_bed,
        "-b", b_bed,
        "-wo"        # write the number of overlapping bases as last column
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)

    total_bp = 0
    for line in result.stdout.strip().splitlines():
        fields = line.split('\t')
        overlap_len = int(fields[-1])  # last column is overlap length
        total_bp += overlap_len

    return total_bp

# Compute overlaps
overlap_introns_bp    = get_overlap_bp(BED_TARGETS, introns_bed)
overlap_exons_bp      = get_overlap_bp(BED_TARGETS, exons_bed)
overlap_intergenic_bp = get_overlap_bp(BED_TARGETS, intergenic_bed)

# 2. Barplot
labels = ["Intronic", "Exonic", "Intergenic"]
values = [overlap_introns_bp, overlap_exons_bp, overlap_intergenic_bp]

colors = [base_colors[label] for label in labels]

total = sum(values)
percentages = [v / total * 100 for v in values]
sns.set_style("white")
plt.figure(figsize=(4, 4))
bars = plt.bar(labels, values, color=colors)
plt.ylabel("Base pairs", fontsize=16)
plt.tight_layout()
plt.xticks (fontsize=16)
plt.yticks (fontsize=16)
# Annotate each bar with percentage
for bar, pct in zip(bars, percentages):
    height = bar.get_height()
    plt.text(
        bar.get_x() + bar.get_width() / 2,
        height*4.5/5,
        f"{pct:.1f}%",          # e.g. 23.4%
        ha="center",
        va="center",
        fontsize=16,
    )
plt.rcParams["svg.fonttype"] = "none"
plt.savefig("results/plots/paper/FigS4A_bar.svg")
plt.show()


#%% overlap between protein coding exons and exonic sites in exomeseq panel 

BED_TARGETS = "data/resources/S07604624_Regions.bed"
EXONS_BED = "data/resources/exons_merged.bed"
OUTPUT_BED = "data/resources/targets_exonic_overlap_segments.bed"

## Create BED of exonic bases within exomeSeq target panel
# 1) intersect
p1 = subprocess.run(
    ["bedtools", "intersect", "-a", BED_TARGETS, "-b", EXONS_BED],
    capture_output=True,
    text=True,
    check=True,
)

# 2) sort
p2 = subprocess.run(
    ["bedtools", "sort", "-i", "-"],
    input=p1.stdout,
    capture_output=True,
    text=True,
    check=True,
)

# 3) merge
p3 = subprocess.run(
    ["bedtools", "merge", "-i", "-"],
    input=p2.stdout,
    capture_output=True,
    text=True,
    check=True,
)

Path(OUTPUT_BED).write_text(p3.stdout)
print(f"Wrote exonic overlap BED to: {OUTPUT_BED}")

def exon_annotation_from_gtf_dict(gtf_dict):
    rows = []
    for gene_name, features in gtf_dict.items():
        gene_info = features.get("gene")
        if gene_info is None:
            continue

        biotype = gene_info.get("gene_biotype", None)
        chrom_gene = gene_info.get("seqname")

        # loop over exon_* entries
        for key, feat in features.items():
            if not key.startswith("exon_"):
                continue

            chrom = feat.get("seqname", chrom_gene)
            start = int(feat["start"])
            end = int(feat["end"])

            rows.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "gene_name": gene_name,
                "gene_biotype": biotype,
            })

    exon_annot = pd.DataFrame(rows)
    return exon_annot


exon_annot = exon_annotation_from_gtf_dict(gtfDict)
BED_TARGETS_EXONS = "data/resources/targets_exonic_overlap_segments.bed"

targets = merge_intervals(load_bed(BED_TARGETS_EXONS))
exons   = exon_annot[exon_annot['gene_biotype'] == 'protein_coding']
exons = merge_intervals(exons)

bp_targets = total_bp(targets)
bp_exons   = total_bp(exons)
bp_overlap = intersect_bp(targets, exons)

bp_only_targets = bp_targets - bp_overlap
bp_only_exons   = bp_exons   - bp_overlap


print(f"Targets bp: {bp_targets:,}")
print(f"Exons bp:   {bp_exons:,}")
print(f"Overlap bp: {bp_overlap:,}")

# ---- plot Venn (by bp) ----
fig, ax = plt.subplots(figsize=(5.2, 5))
v = venn2(subsets=(bp_only_targets, bp_only_exons, bp_overlap),
          set_labels=("Exonic regions in\nExomeSeq\nTarget Panel", "Annotated\nExons\nProtein Coding"), 
          set_colors=('#B4B2EB', 'lightseagreen'),
          ax=ax)

# Optional: format labels as Mb with 1 decimal if large
def fmt(area_bp):
    if area_bp is None: return ""
    return f"{area_bp:,}\nbases"
for region in ("10","01","11"):
    lbl = v.get_label_by_id(region)
    if lbl: lbl.set_text(fmt(int(lbl.get_text())))
    v.get_patch_by_id(region).set_edgecolor("white")
    v.get_patch_by_id(region).set_linewidth(0.8)
    v.get_patch_by_id(region).set_alpha(0.8)

for text in v.subset_labels:
    if text:
        text.set_fontsize(16)
for text in v.set_labels:
    if text:
        text.set_fontsize(16)

plt.rcParams['svg.fonttype'] = 'none'
plt.tight_layout()
plt.savefig ('results/plots/FigS4F.svg')
plt.show()

