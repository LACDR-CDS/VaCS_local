#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Aug  8 13:37:23 2025

@author: rafaella
"""

from collections import defaultdict
from matplotlib_venn import venn3
import pickle
import tqdm
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import subprocess
import os
import seaborn as sns
from pathlib import Path
from io import StringIO
from matplotlib.lines import Line2D 
from collections import Counter
import pysam
import logomaker
from utils.variantScoring import score_small, bucket_order, term_to_bucket, classify_consequence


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
    
pathToReference = 'data/resources/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna'
with open('data/resources/gtfDictNCBI_new.pickle', 'rb') as handle:
    gtfDict = pickle.load(handle)

#%% Get all variant information
dfs = defaultdict(lambda: defaultdict(lambda: defaultdict()))
#use as: dfs['donor1']['exomeSeq']['risk']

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
#SUBSET ALL VARS >DP 10

for key in tqdm.tqdm(dfs.keys()):
    for key2 in methods:
        dfs[key][key2] = dfs[key][key2][dfs[key][key2]['DP_GATK'] >=10]
        
#%% GET GENOMIC MAPPING OF VARIANTS

dictbarplot = defaultdict(lambda: defaultdict())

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
    
for key in tqdm.tqdm(dfs.keys()):
    for key2 in dfs[key].keys():
        dictbarplot[key2]['intergenic'] = dictbarplot[key2]['intergenic'] + len(dfs[key][key2][(dfs[key][key2]['LOCATION'] == 'intergenic') & (dfs[key][key2]['DP_GATK'] >=10)]  )
        dictbarplot[key2]['exonic'] = dictbarplot[key2]['exonic'] + len(dfs[key][key2][(dfs[key][key2]['EXONorINTRON'] == 'exon') & (dfs[key][key2]['DP_GATK'] >=10) ])
        dictbarplot[key2]['intronic'] = dictbarplot[key2]['intronic'] + len(dfs[key][key2][(dfs[key][key2]['EXONorINTRON'] == 'intron') & (dfs[key][key2]['DP_GATK'] >=10 )])
        dictbarplot[key2]['datasets'] = dictbarplot[key2]['datasets'] + 1
            
 # ADD: pull values once to reuse
        inter = len(dfs[key][key2][(dfs[key][key2]['LOCATION'] == 'intergenic') & (dfs[key][key2]['DP_GATK'] >=10)])
        exo   = len(dfs[key][key2][(dfs[key][key2]['EXONorINTRON'] == 'exon') & (dfs[key][key2]['DP_GATK'] >=10)])
        intr  = len(dfs[key][key2][(dfs[key][key2]['EXONorINTRON'] == 'intron') & (dfs[key][key2]['DP_GATK'] >=10) ])
        
        # (your existing 4 += lines can remain exactly as they are)
        
        # ADD: sums of squares for SD
        dictbarplot[key2]['intergenic_ss'] += inter * inter
        dictbarplot[key2]['exonic_ss']     += exo * exo
        dictbarplot[key2]['intronic_ss']   += intr * intr
            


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


#%% PLOT MAPPING WITH PIECHARTS
# Keep everything up to your bar data prep (intergenic, exonic, intronic, *_sd)
spacing_factor =1  # Increase this for more spacing between groups
x = np.arange(len(methods)) * spacing_factor
bar_width = 0.25


# Make space above error bars + labels
ymax = max(
    max(np.array(exonic) + np.array(exonic_sd)),
    max(np.array(intronic) + np.array(intronic_sd)),
    max(np.array(intergenic) + np.array(intergenic_sd)),
)


# ---- Define break limits ----
break_low, break_high = 130_000, 1_500_000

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
fig.text(0.03, 0.5,  'Avg. no. covered variants ≥10 reads',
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
        

plt.rcParams["svg.fonttype"] = "none"
plt.savefig('results/plots/Figure2D.svg')
plt.show()

#%% VARIANT MAPPING JITTER
rows = []
for key in dfs.keys():                 # dataset
    for method in methods:             # e.g. ["RNAseq","exomeSeq","WGS"]
        if method not in dfs[key]:
            continue
        d = dfs[key][method]

        m_dp10   = (d['DP_GATK'] >= 10)
        m_exon   = (d['EXONorINTRON'] == 'exon') & m_dp10
        m_intron = (d['EXONorINTRON'] == 'intron') & m_dp10
        m_inter  = (d['LOCATION'] == 'intergenic') & m_dp10

        rows.extend([
            {"Dataset": key, "Method": method, "Category": "All",        "Count": int(m_dp10.sum())},
            {"Dataset": key, "Method": method, "Category": "Exonic",     "Count": int(m_exon.sum())},
            {"Dataset": key, "Method": method, "Category": "Intronic",   "Count": int(m_intron.sum())},
            {"Dataset": key, "Method": method, "Category": "Intergenic", "Count": int(m_inter.sum())},
        ])

df_jitter = pd.DataFrame(rows)

# --- plotting: rows = methods, cols = categories; share y within each column only ---
order_methods = list(methods)
order_cats    = ["All","Exonic","Intronic","Intergenic"]

# category colors (your barplot palette)
cat_palette = {
    "Exonic":     base_colors.get("Exonic",    "#8FD1BC"),
    "Intronic":   base_colors.get("Intronic",  "#AFA4CD"),
    "Intergenic": base_colors.get("Intergenic","#FBB463"),
    "All":        "#7f7f7f"  # neutral for the All column
}

sns.set(style="whitegrid", font_scale=1.2)
fig, axes = plt.subplots(len(order_methods), len(order_cats),
                         figsize=(12, 8),
                         sharex=False, sharey=False)   # share y within each category column

# ensure 2D array of axes
axes = np.atleast_2d(axes)

for i, meth in enumerate(order_methods):
    for j, cat in enumerate(order_cats):
        ax  = axes[i, j]
        sub = df_jitter[(df_jitter["Method"] == meth) & (df_jitter["Category"] == cat)].copy()
        if sub.empty:
            ax.set_visible(False); continue

        # jittered x around 0 so we can use scatter (for black edges)
        sub["x"] = np.random.uniform(-0.12, 0.12, size=len(sub))

        sns.scatterplot(
            data=sub, x="x", y="Count",
            s=30, alpha=0.85,
            color=cat_palette.get(cat, "gray"),
            edgecolor="black", linewidth=0.6,
            legend=False, ax=ax
        )

        # mean marker (square)
        ax.scatter([0], [sub["Count"].mean()], marker="s", s=64,
                   c=cat_palette.get(cat, "gray"), edgecolor="black", zorder=3)

        # cosmetics per-panel
        ax.set_xlabel("")
        ax.set_xticks([])
        if j == 0:
            ax.set_ylabel(f"{meth}\nVariant count (DP ≥ 10)")
        else:
            ax.set_ylabel("")

        if i == 0:
            ax.set_title(cat, fontsize=14)

# nicer y tick formatting (no scientific notation)
for j in range(len(order_cats)):
    for i in range(len(order_methods)):
        if axes[i, j].has_data():
            axes[i, j].ticklabel_format(axis='y', style='plain')

plt.rcParams["svg.fonttype"] = "none"
plt.tight_layout()

#plt.savefig("results/plots/jitter_var_mapping.svg", bbox_inches="tight")
plt.show()



#%% functions to get variant overlaps


def get_variant_overlap_metrics (dfs, classif):
    '''
    classif : either exon, intron, intergenic or all

    '''
    metrics = []
    
    for key, data in dfs.items():
        if all(k in data for k in ['WGS', 'RNAseq', 'exomeSeq']):
            
            if classif == 'all':
            
                set_rna = set(data['RNAseq']['identifier_variant'])
                set_exome = set(data['exomeSeq']['identifier_variant'])
                set_wgs = set(data['WGS']['identifier_variant'])
                
            elif classif == 'exon':
                set_rna = set(data['RNAseq'][data['RNAseq']['EXONorINTRON'] == 'exon']['identifier_variant'])
                set_exome = set(data['exomeSeq'][data['exomeSeq']['EXONorINTRON'] == 'exon']['identifier_variant'])
                set_wgs = set(data['WGS'][data['WGS']['EXONorINTRON'] == 'exon']['identifier_variant'])
                
            elif classif == 'intron':
                set_rna = set(data['RNAseq'][data['RNAseq']['EXONorINTRON'] == 'intron']['identifier_variant'])
                set_exome = set(data['exomeSeq'][data['exomeSeq']['EXONorINTRON'] == 'intron']['identifier_variant'])
                set_wgs = set(data['WGS'][data['WGS']['EXONorINTRON'] == 'intron']['identifier_variant'])
                    
            elif classif == 'intergenic':
                set_rna = set(data['RNAseq'][data['RNAseq']['LOCATION'] == 'intergenic']['identifier_variant'])
                set_exome = set(data['exomeSeq'][data['exomeSeq']['LOCATION'] == 'intergenic']['identifier_variant'])
                set_wgs = set(data['WGS'][data['WGS']['LOCATION'] == 'intergenic']['identifier_variant'])
    
            total_rna = len(set_rna)
            total_exome = len(set_exome)
            total_wgs = len(set_wgs)
    
            if total_rna == 0 or total_exome == 0 or total_wgs == 0:
                continue
    
            # Unique variants
            unique_rna = set_rna - set_exome - set_wgs
            unique_exome = set_exome - set_rna - set_wgs
            unique_wgs = set_wgs - set_rna - set_exome
    
             # Unique variants
            unique_rna = set_rna - set_exome - set_wgs
            unique_exome = set_exome - set_rna - set_wgs
            unique_wgs = set_wgs - set_rna - set_exome
    
            # Shared sets
            rna_in_exome_only = (set_rna & set_exome) - set_wgs
            rna_in_wgs_only = (set_rna & set_wgs) - set_exome
            rna_in_both = set_rna & set_exome & set_wgs
    
            exome_in_rna_only = (set_exome & set_rna) - set_wgs
            exome_in_wgs_only = (set_exome & set_wgs) - set_rna
            exome_in_both = set_exome & set_rna & set_wgs
    
            wgs_in_exome_only = (set_wgs & set_exome) - set_rna
            wgs_in_rna_only = (set_wgs & set_rna) - set_exome
            wgs_in_both = set_wgs & set_rna & set_exome
    
            metrics.append({
                'Dataset': key,
                'Type': 'full',
                '% unique RNA': len(unique_rna) / total_rna * 100,
                '% unique ExomeSeq': len(unique_exome) / total_exome * 100,
                '% unique WGS': len(unique_wgs) / total_wgs * 100,
                '% RNA in ExomeSeq only': len(rna_in_exome_only) / total_rna * 100,
                '% RNA in WGS only': len(rna_in_wgs_only) / total_rna * 100,
                '% RNA in both ExomeSeq and WGS': len(rna_in_both) / total_rna * 100,
                '% ExomeSeq in RNA only': len(exome_in_rna_only) / total_exome * 100,
                '% ExomeSeq in WGS only': len(exome_in_wgs_only) / total_exome * 100,
                '% ExomeSeq in both RNAseq and WGS': len(exome_in_both) / total_exome * 100,
                '% WGS in ExomeSeq only': len(wgs_in_exome_only) / total_wgs * 100,
                '% WGS in RNAseq only': len(wgs_in_rna_only) / total_wgs * 100,
                '% WGS in both RNAseq and ExomeSeq': len(wgs_in_both) / total_wgs * 100,
                'total_rna': len(set_rna),
                'total_exome': len(set_exome),  
                'total_WGS': len(set_wgs),
                'unique RNA': len(unique_rna),
                'unique ExomeSeq': len(unique_exome),
                'unique WGS': len(unique_wgs),
                'RNA in ExomeSeq only': len(rna_in_exome_only),
                'RNA in WGS only': len(rna_in_wgs_only),
                'RNA in both ExomeSeq and WGS': len(rna_in_both),
                'ExomeSeq in RNA only': len(exome_in_rna_only),
                'ExomeSeq in WGS only': len(exome_in_wgs_only),
                'ExomeSeq in both RNAseq and WGS': len(exome_in_both),
                'WGS in ExomeSeq only': len(wgs_in_exome_only),
                'WGS in RNAseq only': len(wgs_in_rna_only),
                'WGS in both RNAseq and ExomeSeq': len(wgs_in_both)
    
    
            })
            
    return metrics

def venn3_from_metrics (metrics, positions, title):
    
    # Initialize data containers
    rna_only = []
    exome_only = []
    wgs_only = []
    rna_exome_only = []
    rna_wgs_only = []
    exome_wgs_only = []
    shared_all = []
    
    # For percent labels
    percent_labels = {
        '100': [],
        '010': [],
        '001': [],
        '110': [],
        '101': [],
        '011': [],
        '111': []
    }
    
    # Populate from metrics
    for row in metrics:
        if row['Type'] == 'full':
            # Absolute counts
            rna_only.append(row['unique RNA'])
            exome_only.append(row['unique ExomeSeq'])
            wgs_only.append(row['unique WGS'])
    
            rna_exome_only.append(row['RNA in ExomeSeq only'])
            rna_wgs_only.append(row['RNA in WGS only'])
            exome_wgs_only.append(row['ExomeSeq in WGS only'])
    
            shared_all.append(row['RNA in both ExomeSeq and WGS'])
    
            # Percent values
            percent_labels['100'].append(row['% unique RNA'])
            percent_labels['010'].append(row['% unique ExomeSeq'])
            percent_labels['001'].append(row['% unique WGS'])
    
            percent_labels['110'].append((row['% RNA in ExomeSeq only'], row['% ExomeSeq in RNA only']))
            percent_labels['101'].append((row['% RNA in WGS only'], row['% WGS in RNAseq only']))
            percent_labels['011'].append((row['% ExomeSeq in WGS only'], row['% WGS in ExomeSeq only']))
            percent_labels['111'].append((
                row['% RNA in both ExomeSeq and WGS'],
                row['% ExomeSeq in both RNAseq and WGS'],
                row['% WGS in both RNAseq and ExomeSeq']
            ))
    
    # Mean counts (for Venn areas)
    def avg(vals): return np.mean(vals) if vals else 0
    
    areas = {
        '100': avg(rna_only),
        '010': avg(exome_only),
        '001': avg(wgs_only),
        '110': avg(rna_exome_only),
        '101': avg(rna_wgs_only),
        '011': avg(exome_wgs_only),
        '111': avg(shared_all)
    }
    
    # Mean % values (for annotation)
    def avg_tuple(lst, i): return np.mean([x[i] for x in lst]) if lst else 0
    
    annotations = {
        '100': f"{avg(percent_labels['100']):.1f}%",
        '010': f"{avg(percent_labels['010']):.1f}%",
        '001': f"{avg(percent_labels['001']):.1f}%",
        '110': f"{avg_tuple(percent_labels['110'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['110'], 1):.1f}% ExomeSeq",
        #'101': f"{avg_tuple(percent_labels['101'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['101'], 1):.1f}% WGS",
        #'011': f"{avg_tuple(percent_labels['011'], 0):.1f}% ExomeSeq\n{avg_tuple(percent_labels['011'], 1):.1f}% WGS",
        #'111': f"{avg_tuple(percent_labels['111'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['111'], 1):.1f}% ExomeSeq\n{avg_tuple(percent_labels['111'], 2):.1f}% WGS"
    }
    
    # Plot Venn3
    plt.figure(figsize=(6.5, 6))
    v = venn3(
        subsets=(areas['100'], areas['010'], areas['110'],
                 areas['001'], areas['101'], areas['011'], areas['111']),
        set_labels=('RNAseq', 'ExomeSeq', 'WGS'),
        set_colors=['lightseagreen', 'lightsalmon', 'cornflowerblue'],
        alpha=0.8
    )
    
    # Add annotations
    for region_id, text in annotations.items():
        label = v.get_label_by_id(region_id)
        if label:
            label.set_text(text)
            label.set_fontsize(15)
    
    # Make outer labels bigger
    for label in v.set_labels:
        if label:
            label.set_fontsize(15)
    
    # Clear the rest
    for region_id in ['111', '110', '101', '011']:
        label = v.get_label_by_id(region_id)
        if label:
            label.set_text('')
    # Colors for overlaps
    colors = {
        '110': '#D3EFD6',
        '101': '#7DEAFF',
        '011': '#F9DFFC',
        '111': '#AFCFDC'
    }
    
    # Text content for each double overlap
    overlap_labels = {
        '110': f"{avg_tuple(percent_labels['110'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['110'], 1):.1f}% ExomeSeq",
        '101': f"{avg_tuple(percent_labels['101'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['101'], 1):.1f}% WGS",
        '011': f"{avg_tuple(percent_labels['011'], 0):.1f}% ExomeSeq\n{avg_tuple(percent_labels['011'], 1):.1f}% WGS",
        '111': f"{avg_tuple(percent_labels['111'], 0):.1f}% RNAseq\n{avg_tuple(percent_labels['111'], 1):.1f}% ExomeSeq\n{avg_tuple(percent_labels['111'], 2):.1f}% WGS"
    
    }
    
    
    # Add text boxes for overlaps
    for key, pos in positions.items():
        plt.text(
            pos[0], pos[1],
            overlap_labels[key],
            fontsize=15,
            ha='center',
            va='center',
            bbox=dict(
                boxstyle='round,pad=0.4',
                facecolor=colors[key],
                edgecolor='white',
                linewidth=1.5
            )
        )
    #plt.tight_layout()
    plt.rcParams["svg.fonttype"] = "none"
    plt.savefig(f'{title}.svg')
    plt.show()


##  PLOT EXONIC EXON
metrics_all = get_variant_overlap_metrics(dfs, 'exon')
positions = {
    '110': (0, 0.7), #R, E
    '101': (-0.5, 0.22), #R, W
    '011': (0.4, 0.22), #E, W
    '111':(-0.05, -0.02) #all
}
venn3_from_metrics(metrics_all, positions, 'Fig3B')



#%% JITTER PLOT RAW NUMBERS FOR OVERLAPS 

#get colours
# Venn circle colors
venn_set_colors = {
    'RNAseq':   'lightseagreen',
    'ExomeSeq': 'lightsalmon',
    'WGS':      'cornflowerblue',
}

# Venn overlap fill colors you used
venn_overlap_colors = {
    'RNA∩Exome': '#D3EFD6',  # your '110'
    'RNA∩WGS':   '#7DEAFF',  # your '101'
    'Exome∩WGS': '#F9DFFC',  # your '011'
    'All three':        '#AFCFDC',  # your '111'
}

# Build the area→color palette for jitter plots (singles from circle colors)
area_colors = {
    '%RNA only':   venn_set_colors['RNAseq'],
    'RNA only':   venn_set_colors['RNAseq'],
    'Exome only': venn_set_colors['ExomeSeq'],
    'WGS only':   venn_set_colors['WGS'],
    **venn_overlap_colors
}
# ---- helper: convert metrics -> long table of COUNTS ----
def metrics_to_long_counts(metrics):
    rows = []
    for m in metrics:
        if m.get('Type') != 'full':
            continue
        ds = m['Dataset']
        # 7 disjoint areas
        rows += [
            {"Dataset": ds, "Area": "RNA only",             "Count": m["unique RNA"]},
            {"Dataset": ds, "Area": "Exome only",           "Count": m["unique ExomeSeq"]},
            {"Dataset": ds, "Area": "WGS only",             "Count": m["unique WGS"]},
            {"Dataset": ds, "Area": "RNA∩Exome",            "Count": m["RNA in ExomeSeq only"]},
            {"Dataset": ds, "Area": "RNA∩WGS",              "Count": m["RNA in WGS only"]},
            {"Dataset": ds, "Area": "Exome∩WGS",            "Count": m["ExomeSeq in WGS only"]},
            {"Dataset": ds, "Area": "All three",            "Count": m["RNA in both ExomeSeq and WGS"]},
            {"Dataset": ds, "Area": "%RNA only",             "Count": m["% unique RNA"]}
        ]
    return pd.DataFrame(rows)

# pick which classification you want (you already computed these):
# metrics_all / metrics_exon / metrics_intron / metrics_intergenic
metrics_all = get_variant_overlap_metrics(dfs, 'exon')
long_counts = metrics_to_long_counts(metrics_all)


order_areas = ["RNA only","Exome only","WGS only",
               "RNA∩Exome","RNA∩WGS","Exome∩WGS","All three", "%RNA only"]

import math
sns.set(style="whitegrid", font_scale=1.2)
# layout: choose rows/cols (here 2 rows × 4 cols for 7 panels)
n = len(order_areas)
ncols = 4
nrows = math.ceil(n / ncols)

fig, axes = plt.subplots(nrows, ncols, figsize=(3.2*ncols, 3.4*nrows), sharey=False)
axes = np.array(axes).reshape(-1)  # flatten

for i, area in enumerate(order_areas):
    ax = axes[i]
    sub = long_counts[long_counts["Area"] == area].copy()
    if sub.empty:
        ax.set_visible(False)
        continue

    # jitter x for scatter so we can add edgecolors
    x0 = i  # not used as tick; just a base
    sub["x"] = np.random.uniform(-0.12, 0.12, size=len(sub))

    sns.scatterplot(
        data=sub, x="x", y="Count",
        s=50, alpha=0.9, color=area_colors[area],
        edgecolor="black", linewidth=0.6, legend=False, ax=ax
    )

    # mean marker
    ax.scatter([0], [sub["Count"].mean()], marker="s", s=60,
               c=area_colors[area], edgecolor="black", zorder=3)

    # cosmetics per-panel
    ax.set_title(area, fontsize=16)
    ax.set_xlabel("")
    ax.set_xticks([])
    ax.set_ylabel("%of RNAseq variants" if area == "%RNA only" else "Variant Count")

# hide any extra axes
for k in range(i+1, len(axes)):
    axes[k].set_visible(False)
plt.tight_layout(); 
plt.rcParams["svg.fonttype"] = "none"
plt.savefig('results/plots/FigS3A.svg')
plt.show()


#%% helper functions for depth extraction

def is_snv(idv: str) -> bool:
    try:
        chrom, pos, ref, alt = idv.split('-', 3)
    except ValueError:
        return False
    return (len(ref) == 1) and (len(alt) == 1) and ref in "ACGT*" and alt in "ACGT*"


def count_ref_alt_from_pileup(bases: str, ref: str, alt: str):
    ref = ref.upper(); alt = alt.upper()
    DP_REF = DP_ALT = DP = 0
    i = 0
    while i < len(bases):
        c = bases[i]
        if c == '^':
            i += 2
            continue
        if c in '$<>*':
            i += 1
            continue
        if c in '+-':  # skip indel annotation
            i += 1
            j = i
            while j < len(bases) and bases[j].isdigit():
                j += 1
            k = int(bases[i:j]) if j > i else 0
            i = j + k
            continue

        base = ref if c in '.,' else c.upper()
        DP += 1
        if base == ref:
            DP_REF += 1
        if base == alt:
            DP_ALT += 1
        i += 1

    return DP_REF, DP_ALT, DP


def run_samtools_depth_multi(bed_path, bams, labels, threads = 30, mapq = 20, baseq = 20):
    """
    Runs one 'samtools depth' on multiple BAMs at once.
    Returns columns: CHROM, POS, DP_<label> for each label.
    Missing BAMs are handled by returning 0 depth columns for them.
    """
    assert len(bams) == len(labels)

    # keep only existing bams, but remember mapping to fill missing with 0 later
    exists_mask = [Path(b).exists() for b in bams]
    existing_bams = [b for b, ok in zip(bams, exists_mask) if ok]
    existing_labels = [lab for lab, ok in zip(labels, exists_mask) if ok]

    # base frame with all sites (so we can left-join)
    sites_df = pd.read_csv(bed_path, sep="\t", header=None, names=["CHROM", "start0", "end1"])
    sites_df["POS"] = sites_df["end1"].astype(int)
    out_df = sites_df[["CHROM", "POS"]].drop_duplicates().copy()

    if existing_bams:
        cmd = [
            "samtools", "depth",
            "-@", str(threads),
            "-b", str(bed_path),
            "-q", str(mapq),
            "-Q", str(baseq),
            "-a",
            *existing_bams
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)

        # depth output: CHROM POS DP1 DP2 ... in BAM order
        colnames = ["CHROM", "POS"] + [f"DP_{lab}" for lab in existing_labels]
        depth_df = pd.read_csv(StringIO(res.stdout), sep="\t", header=None, names=colnames)
        depth_df["POS"] = depth_df["POS"].astype(int)

        out_df = out_df.merge(depth_df, on=["CHROM", "POS"], how="left")

    # add missing columns as zeros
    for b, lab, ok in zip(bams, labels, exists_mask):
        col = f"DP_{lab}"
        if col not in out_df.columns:
            out_df[col] = 0

    # fill
    for lab in labels:
        col = f"DP_{lab}"
        out_df[col] = out_df[col].fillna(0).astype(int)

    return out_df


def run_mpileup_ref_alt(df_sites, bed_path, bam_path, ref_fa,
                        alt_col, prefix, threads = 30, mapq = 20, baseq= 20):
    """
    Returns: CHROM POS REF ALT + DP_<prefix>_REF, DP_<prefix>_ALT, DP_<prefix>_mpileup
    If BAM missing, returns zeros for all rows.
    """
    # ensure bed exists for these sites (single-bp)
    bed_df = df_sites[['CHROM', 'POS']].drop_duplicates().copy()
    bed_df['start0'] = bed_df['POS'].astype(int) - 1
    bed_df['end1']   = bed_df['POS'].astype(int)
    bed_df[['CHROM','start0','end1']].to_csv(bed_path, sep="\t", header=False, index=False)

    out_cols = [
        "CHROM","POS","REF",alt_col,
        f"DP_{prefix}_REF", f"DP_{prefix}_ALT", f"DP_{prefix}_mpileup"
    ]

    if not Path(bam_path).exists():
        out = df_sites[['CHROM','POS','REF',alt_col]].copy()
        out[f"DP_{prefix}_REF"] = 0
        out[f"DP_{prefix}_ALT"] = 0
        out[f"DP_{prefix}_mpileup"] = 0
        return out[out_cols]

    cmd = [
        "samtools","mpileup",
        "-l", str(bed_path),
        "-f", ref_fa,
        "-q", str(mapq),
        "-Q", str(baseq),
        "-B", "-A",
        bam_path
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)

    # parse mpileup into dict by (chrom,pos): (ref_base, depth, bases)
    pile = {}
    for line in res.stdout.splitlines():
        parts = line.split('\t')
        if len(parts) < 5:
            continue
        chrom, pos, ref_base, depth, bases = parts[:5]
        pile[(chrom, int(pos))] = (ref_base.upper(), int(depth), bases)

    rows = []
    for r in df_sites.itertuples(index=False):
        chrom = getattr(r, "CHROM")
        pos   = int(getattr(r, "POS"))
        ref   = getattr(r, "REF")
        alt   = getattr(r, alt_col)
        key = (chrom, pos)
        if key in pile:
            _, _, bases = pile[key]
            DP_REF, DP_ALT, DP = count_ref_alt_from_pileup(bases, ref, alt)
        else:
            DP_REF = DP_ALT = DP = 0
        rows.append({
            "CHROM": chrom,
            "POS": pos,
            "REF": ref,
            alt_col: alt,
            f"DP_{prefix}_REF": int(DP_REF),
            f"DP_{prefix}_ALT": int(DP_ALT),
            f"DP_{prefix}_mpileup": int(DP)
        })

    return pd.DataFrame(rows)[out_cols]

#%% EXTRACT depth at unique RNAseq variants

alt_col = "ALT"

dfs_rnaunique = {}

for key in datasets:
    out_dir  = Path(f"results/{key}_RNAseq")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "variants_uniqueRNA.csv.gz"
    
    if os.path.exists(out_path):
        df_unique = pd.read_csv(out_path, compression = 'gzip')
    else:
    
        # 1) Unique RNA exon SNVs
        set_rna   = set(dfs[key]['RNAseq'][dfs[key]['RNAseq']['EXONorINTRON'] == 'exon']['identifier_variant'])
        set_exome = set(dfs[key]['exomeSeq'][dfs[key]['exomeSeq']['EXONorINTRON'] == 'exon']['identifier_variant'])
        set_wgs   = set(dfs[key]['WGS'][dfs[key]['WGS']['EXONorINTRON'] == 'exon']['identifier_variant'])
    
        snv_rna   = {v for v in set_rna   if is_snv(v)}
        snv_exome = {v for v in set_exome if is_snv(v)}
        snv_wgs   = {v for v in set_wgs   if is_snv(v)}
    
        unique_rna_ids = snv_rna - snv_exome - snv_wgs
        df_unique = dfs[key]['RNAseq'][dfs[key]['RNAseq']['identifier_variant'].isin(unique_rna_ids)].copy()
    
        if df_unique.empty:
            df_unique.to_csv(out_path, index=False, compression="gzip")
            dfs_rnaunique[key] = df_unique
            continue
    
        df_unique['POS'] = df_unique['POS'].astype(int)
    
        # 2) Build one BED for depth extraction (single bp)
        sites = df_unique[['CHROM','POS']].drop_duplicates().copy()
        sites['start0'] = sites['POS'] - 1
        sites['end1']   = sites['POS']
        bed_depth = out_dir / "unique_sites_depth.bed"
        sites[['CHROM','start0','end1']].to_csv(bed_depth, sep="\t", header=False, index=False)
    
        # 3) Define BAMs
        bam_rna_orig   = f"data/{key}_RNAseq/STARaligner/Aligned_sorted.out.bam"
        bam_exome_orig = f"data/{key}_exomeSeq/bwa/Aligned_sorted.bam"
        bam_wgs_orig   = f"data/{key}_WGS/bwa/Aligned_sorted.bam"
    
    
        # 4) DP from samtools depth (origbam)
        depth_orig = run_samtools_depth_multi(
            bed_depth,
            bams=[bam_rna_orig, bam_exome_orig, bam_wgs_orig],
            labels=["RNAseq_origbam", "exomeSeq_origbam", "WGS_origbam"]
        )

    
        # 5) Merge depths into df_unique
        df_unique = df_unique.merge(depth_orig, on=["CHROM","POS"], how="left")

        # 6) REF/ALT counts via mpileup (RNAseq + WGS only; origbam + HCbam)
        df_sites = df_unique[['CHROM','POS','REF',alt_col]].drop_duplicates().copy()
        bed_pile = out_dir / "sites.tmp.bed"
    
        wgs_orig = run_mpileup_ref_alt(df_sites, bed_pile, bam_wgs_orig, pathToReference, alt_col, prefix="WGS_origbam")
        rna_orig = run_mpileup_ref_alt(df_sites, bed_pile, bam_rna_orig, pathToReference, alt_col, prefix="RNAseq_origbam")

    
        merge_cols = ["CHROM","POS","REF",alt_col]
        df_unique = df_unique.merge(wgs_orig, on=merge_cols, how="left")
        df_unique = df_unique.merge(rna_orig, on=merge_cols, how="left")
    

        # 7) Fill NA -> 0 for all added numeric cols
        numeric_cols = [c for c in df_unique.columns if c.startswith("DP_")]
        for c in numeric_cols:
            df_unique[c] = df_unique[c].fillna(0).astype(int)
    
        # 8) Save
        df_unique.to_csv(out_path, index=False, compression="gzip")
    dfs_rnaunique[key] = df_unique



#%% PLOT violin of depth at RNASeq unique variants

frames = []
for key in tqdm.tqdm(dfs_rnaunique.keys()):
    df = dfs_rnaunique[key].copy()

    # Pull depths for BAM samtools depth)
    need_cols = [
        "DP_exomeSeq_origbam", "DP_WGS_origbam"
    ]
    missing = [c for c in need_cols if c not in df.columns]
    if missing:
        raise ValueError(f"{key}: missing columns: {missing}")

    sub = df[need_cols].apply(pd.to_numeric, errors="coerce")
    frames.append(sub)

all_df = pd.concat(frames, ignore_index=True)

# ---- tidy format for seaborn ----
plot_df = all_df.melt(var_name="Assay", value_name="Depth").dropna()
# Assay looks like "DP_exomeSeq_origbam" → parse method + bam type
plot_df["Method"] = plot_df["Assay"].str.replace("^DP_", "", regex=True).str.split("_").str[0]
plot_df["BAM"]    = plot_df["Assay"].str.split("_").str[-1]   # origbam / HCbam

# optional: trim top 1% per (BAM, Method) for readability
q99 = plot_df.groupby(["BAM","Method"])["Depth"].quantile(0.99)
plot_df = plot_df.join(q99.rename("q99"), on=["BAM","Method"])
plot_df = plot_df[plot_df["Depth"] < plot_df["q99"]].drop(columns=["q99"])
# ---- Single-panel violin plot ----
sns.set(style="white", font_scale=1.5)
plt.rcParams["svg.fonttype"] = "none"

fig, ax = plt.subplots(figsize=(5, 4))

sns.violinplot(
    data=plot_df,
    x="Method",
    y="Depth",
    hue="Method",
    order=["exomeSeq", "WGS"],
    palette=base_colors,
    cut=0,
    inner="quartile",
    density_norm="width",
    legend=False,
    ax=ax
)

ax.set_xlabel("")
ax.set_ylabel("No. reads at RNA-seq\nunique variant positions")
ax.set_xticks([0, 1])
ax.set_xticklabels(["WES", "WGS"])

plt.tight_layout()
plt.savefig( "results/plots/Fig3C_violin.svg", bbox_inches="tight")
plt.show()



#%% PIECHART SUPPORT IN WGS

dfp = pd.concat(dfs_rnaunique.values(), ignore_index=True)

# Classify
dfp["support_class"] = np.select(
    [
        dfp["DP_WGS_origbam_ALT"] > 0,                          # supported
        (dfp["DP_WGS_origbam_REF"] > 0) & (dfp["DP_WGS_origbam_ALT"] == 0), # not supported (has ref)
        (dfp["DP_WGS_origbam_REF"] == 0) & (dfp["DP_WGS_origbam_ALT"] == 0) # not covered
    ],
    [
        "Supported in WGS",
        "Not supported (ALT DP=0, REF>0)",
        "Not covered (REF=0, ALT=0)"
    ],
    default="Other"
)

# Count in desired order
order = [
    "Supported in WGS",
    "Not supported (ALT DP=0, REF=0+)",  # label for legend; we'll map next line
    "Not covered (REF=0, ALT=0)"
]
# map label text exactly as you want in the pie
label_map = {
    "Supported in WGS": "Supported in WGS",
    "Not supported (ALT DP=0, REF>0)": "Not supported in WGS",
    "Not covered (REF=0, ALT=0)": "Not covered in WGS"
}

counts = (dfp["support_class"]
          .value_counts()
          .reindex(["Supported in WGS",
                    "Not supported (ALT DP=0, REF>0)",
                    "Not covered (REF=0, ALT=0)"], fill_value=0))

labels = [label_map[k] for k in counts.index]
colors = ["#7BD196", "lightcoral", "grey"]  # green, purple, grey
explode = (0.1, 0, 0)  # explode the supported slice (tweak as you like)
fig, ax = plt.subplots(figsize=(4.6, 4.6))

# 1) No labels on the pie, just percentages
wedges, texts, autotexts = ax.pie(
    counts.values,
    labels=None,                 # <--- remove labels here
    colors=colors,
    startangle=90,
    explode=explode,
    autopct=lambda p: f"{p:.1f}%",
    textprops={"fontsize": 15}
)

ax.axis("equal")

# 2) Legend with colored dots on the side
#    (one dot per slice)
handles = [
    plt.Line2D(
        [0], [0],
        marker="o",
        color="w",
        markerfacecolor=c,
        markersize=12,
        linestyle="None",
        label=lab
    )
    for lab, c in zip(labels, colors)
]

ax.legend(
    handles=handles,
    loc="center left",
    bbox_to_anchor=(1.02, 0.5),
    frameon=False,
    fontsize=13,
    title='Variants unique to RNAseq:',
    title_fontsize=13
)
plt.rcParams["svg.fonttype"] = "none"
plt.tight_layout()
plt.savefig("results/plots/Fig3C_pie.svg", bbox_inches = "tight")
plt.show()



#%% SNP classification all exonic variants
cat_order = [
    'A -> G / T -> C',
    'G -> A / C -> T',
    'A -> C / T -> G',
    'C -> A / G -> T',
    'A -> T / T -> A',
    'C -> G / G -> C',
    'Other'
]

category_colors = {
    'A -> G / T -> C': 'lightskyblue',
    'A -> C / T -> G': 'mediumpurple',
    'A -> T / T -> A': 'palegreen',
    'C -> A / G -> T': 'pink',
    'C -> G / G -> C': 'coral',
    'G -> A / C -> T': 'khaki',
    'Other': 'mediumvioletred'
}

def categorize_snp(ref, alt):
    if (ref, alt) in [('A', 'G'), ('T', 'C')]:
        return 'A -> G / T -> C'
    elif (ref, alt) in [('G', 'A'), ('C', 'T')]:
        return 'G -> A / C -> T'
    elif (ref, alt) in [('A', 'C'), ('T', 'G')]:
        return 'A -> C / T -> G'
    elif (ref, alt) in [('C', 'A'), ('G', 'T')]:
        return 'C -> A / G -> T'
    elif (ref, alt) in [('A', 'T'), ('T', 'A')]:
        return 'A -> T / T -> A'
    elif (ref, alt) in [('C', 'G'), ('G', 'C')]:
        return 'C -> G / G -> C'
    return 'Other'


def collect_method_snps(method):
    frames = []
    for key in dfs.keys():
        if method not in dfs[key]:
            continue
        dfm = dfs[key][method][dfs[key][method]['EXONorINTRON'] == 'exon']
        if dfm is None or dfm.empty:
            continue
        sub = dfm[['REF','ALT']].dropna()
        if sub.empty:
            continue
        sub['Category'] = [categorize_snp(r, a) for r, a in zip(sub['REF'], sub['ALT'])]
        frames.append(sub[['Category']])
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=['Category'])

def pct_series(counts):
    total = counts.sum()
    return (counts / total * 100.0) if total > 0 else counts.astype(float)


#%% SNP CLASSIF RNASEQ UNIQUE IN ORIG BAM

dfp = pd.concat(dfs_rnaunique.values(), ignore_index=True)

# 1) choose the data (unsupported only)
data = dfp.loc[dfp["DP_WGS_origbam_ALT"] == 0 ]

# 2) keep SNVs only (safety), and build categories
sub = data[['REF','ALT']].dropna().copy()
sub = sub[(sub['REF'].str.len()==1) & (sub['ALT'].str.len()==1)]
sub['REF'] = sub['REF'].str.upper()
sub['ALT'] = sub['ALT'].str.upper()
sub['Category'] = [categorize_snp(r, a) for r, a in zip(sub['REF'], sub['ALT'])]

# 3) counts in the fixed order (zeros allowed)
counts = sub['Category'].value_counts().reindex(cat_order, fill_value=0)

# 4) plot one pie
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(4, 4))

def autopct_if_nonzero(pct):
    return f"{pct:.1f}%" if pct >= 0.5 else ""

sizes  = counts.values
labels = counts.index
colors = [category_colors[c] for c in labels]

print (counts)

wedges, texts, autotexts = ax.pie(
    sizes,
    labels=None,                    # legend instead of inline labels
    colors=colors,
    explode=(0.1, 0.1, 0, 0, 0, 0, 0),  
    startangle=90,
    autopct=autopct_if_nonzero,
    pctdistance=0.8,
    textprops={'fontsize': 18},
    wedgeprops=dict(linewidth=1, edgecolor='white', alpha=0.95),
)
ax.axis('equal')
ax.set_title("Variants unique to RNA", fontsize=20)

plt.tight_layout()
plt.rcParams["svg.fonttype"] = "none"
plt.savefig('results/plots/Fig3E.svg', bbox_inches='tight')
plt.show()




#%% VEP of RNAseq unique unsupported variants

bucket_colors = {
    "loss of function":              "#d73027",  # red
    "missense":              "#fc8d59",  # orange
    "synonymous":            "#fee090",  # light yellow
    "UTR":                   "#91bfdb",  # light blue
    "splice region/intronic":"#4575b4",  # dark blue
    "noncoding/regulatory\nregion":  "#74c476",  # green
    "unknown":               "#bdbdbd",  # grey
}


buckets = defaultdict(list)


for key in dfs:
    for method in dfs[key].keys():
        dfs[key][method]["consequence_bucket"] = dfs[key][method].VEP_CONSEQ.apply(classify_consequence)

        bucket_counts = (
            dfs[key][method][dfs[key][method]['EXONorINTRON'] == 'exon']["consequence_bucket"]
            .value_counts()
            .reindex(bucket_colors.keys(), fill_value=0)
        )
        buckets[method].append(bucket_counts)


bucket_counts_per_method = {
    method: pd.concat(series_list, axis=1).sum(axis=1)
    for method, series_list in buckets.items()
}


## PIECHART

dfp = pd.concat(dfs_rnaunique.values(), ignore_index=True)
## choose the data (unsupported only)
dfp = dfp.loc[dfp["DP_WGS_origbam_ALT"] == 0 ]
dfp["consequence_bucket"] = dfp.VEP_CONSEQ.apply(classify_consequence)



# assumes: dfp has columns REF, ALT_RNAseq, and optionally 'supported
bucket_counts = (
    dfp["consequence_bucket"]
    .value_counts()
    .reindex(bucket_colors.keys(), fill_value=0)
)

print (bucket_counts)
plt.figure(figsize=(6, 6))

# Pie without labels (they will go in the legend instead)
wedges, texts, autotexts = plt.pie(
    bucket_counts.values,
    labels=None,
    colors=[bucket_colors[b] for b in bucket_counts.index],
    autopct="%1.1f%%",
    startangle=90,
    counterclock=False,
    textprops={"fontsize": 14},
)

# Create dot handles for legend
handles = []
labels = []
for bucket in bucket_counts.index:
    handles.append(
        Line2D(
            [0], [0],
            marker="o",
            color="none",
            markerfacecolor=bucket_colors[bucket],
            markersize=10,
            markeredgecolor='white'
        )
    )
    labels.append(bucket)

# Legend on the side
plt.legend(
    handles,
    labels,
    title="Variant consequence",
    fontsize=14,
    title_fontsize=14,
    loc="center left",
    bbox_to_anchor=(1.05, 0.5),  # move legend outside plot
    borderaxespad=0.,
    frameon = False
)
plt.rcParams["svg.fonttype"] = "none"
plt.tight_layout()
plt.savefig('results/plots/Fig3D.svg', bbox_inches = 'tight')
plt.show()

#%% PLOT BAR CHART

sns.set_style('white')

# 1) Expand comma-separated consequences into atomic terms
all_terms = (
    dfp["VEP_CONSEQ"]
    .dropna()
    .astype(str)
    .str.split(",")
    .explode()             # one row per term
    .str.strip()
)
all_terms = all_terms[all_terms != "-"]   # drop placeholders if you have them

# 2) Count each term
term_counts = Counter(all_terms)


# sort by count (descending)
cons_terms = [t for t, c in term_counts.most_common()]
counts     = [term_counts[t] for t in cons_terms]

# 3) Map each atomic term to a bucket → color
term_buckets = [
    term_to_bucket.get(t, "unknown")
    for t in cons_terms
]

bar_colors = [bucket_colors.get(b, "#bdbdbd") for b in term_buckets]

# 4) Make prettier labels: remove trailing "_variant"
pretty_labels = [t.replace("_variant", "") for t in cons_terms]

# 5) Horizontal bar plot
plt.figure(figsize=(7, 5.5))

y_pos = range(len(cons_terms))
plt.barh(y_pos, counts, color=bar_colors)

plt.xlabel("Number of variant effect annotations", fontsize=14)
plt.yticks(y_pos, pretty_labels, fontsize=14)

# 6) Write the counts at the end of each bar
for i, v in enumerate(counts):
    plt.text(
        v * 1.02,      # a little to the right of the bar
        i,
        str(v),
        va="center",
        ha="left",
        fontsize=14,
    )
# 6) Write the counts at the end of each bar

# log transform x-axis
# Legend based on buckets
handles, labels = [], []
for b, c in bucket_colors.items():
    if b in term_buckets:
        handles.append(plt.Rectangle((0, 0), 1, 1, color=c))
        labels.append(b)
plt.rcParams["svg.fonttype"] = "none"
plt.tight_layout()
plt.savefig('results/plots/FigS3B.svg', bbox_inches = 'tight')
plt.show()

#%% MOTIFS AROUND UNIQUE RNASEQ UNSUPPORTED

dfp = pd.concat(dfs_rnaunique.values(), ignore_index=True)
## choose the data (unsupported only)
data = dfp.loc[dfp["DP_WGS_origbam_ALT"] == 0 ]
# 2) keep SNVs only (safety), and build categories
data = data[(data['REF'].str.len()==1) & (data['ALT'].str.len()==1)]
data ['Category'] = [categorize_snp(r, a) for r, a in zip(data ['REF'], data ['ALT'])]


cat= 'A -> G / T -> C'

sub = data [data .Category == cat]

## Get flanking regions of 10bp
fasta_path = "data/resources/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna"
fa = pysam.FastaFile(fasta_path)

def fetch_window_21(chrom, pos1): 
    # pos1 is 1-based 
    start0 = pos1 - 1 - FLANK 
    end0 = pos1 - 1 + FLANK + 1 
    left_pad = 0 
    if start0 < 0: 
        left_pad = -start0 
        start0 = 0 
    seq = fa.fetch(str(chrom), start0, end0).upper() 
    seq = ("N" * left_pad) + seq 
    if len(seq) < WINDOW: 
        seq += "N" * (WINDOW - len(seq)) 
    return seq


FLANK = 10
WINDOW = 2 * FLANK + 1  # 21
# ... fetch_window uses FLANK/WINDOW ...

sub["window_21"] = [fetch_window_21(c, p) for c, p in zip(sub["CHROM"], sub["POS"])]

seqs = sub["window_21"]
alphabet = ["A","C","G","T"]

counts = pd.DataFrame(0, index=range(WINDOW), columns=alphabet, dtype=float)
for s in seqs:
    for i, b in enumerate(s):
        if b in alphabet:
            counts.loc[i, b] += 1

freq = counts.div(counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)

eps = 1e-9
H = -(freq * np.log2(freq + eps)).sum(axis=1)
R = 2 - H
ic = freq.mul(R, axis=0)
# how many bases to show on each side in the LOGO (can be <= FLANK)

##plot
PLOT_FLANK = 5   # change to 3, 7, etc.

CENTER = FLANK
start = CENTER - PLOT_FLANK
end   = CENTER + PLOT_FLANK + 1  # inclusive of center

ic_zoom = ic.iloc[start:end].copy()
ic_zoom.index = range(len(ic_zoom))  # 0..(2*PLOT_FLANK)

fig, ax = plt.subplots(figsize=(7, 4))
logomaker.Logo(ic_zoom, ax=ax)

ax.set_ylabel("bits")
ax.set_xlabel("position relative to SNP")

# ticks: -PLOT_FLANK .. +PLOT_FLANK
ax.set_xticks(range(2 * PLOT_FLANK + 1))
ax.set_xticklabels(range(-PLOT_FLANK, PLOT_FLANK + 1))

plt.rcParams["svg.fonttype"] = "none"
plt.savefig(f'results/plots/Fig3F.svg', bbox_inches = 'tight')

plt.tight_layout()
plt.show()
    
    
#%% RNA UNIQUE VARIANTS A->G RECURRENCE HEATMAP

def set_visible(artists, vis):
    for a in artists:
        a.set_visible(vis)

for key in dfs_rnaunique.keys():
    dfs_rnaunique[key]['dataset'] = key
## OVERLAP RNAseq unique variants 
dfp = pd.concat(dfs_rnaunique.values(), ignore_index=True)
## choose the data (unsupported only)
data = dfp.loc[dfp["DP_WGS_origbam_ALT"] == 0 ]
# 2) keep SNVs only (safety), and build categories
data = data[(data['REF'].str.len()==1) & (data['ALT'].str.len()==1)]
data ['Category'] = [categorize_snp(r, a) for r, a in zip(data ['REF'], data ['ALT'])]


cats = [ 'A -> G / T -> C', 'G -> A / C -> T' ]

cat = cats[0]
sub = data [data .Category == cat]
    

# binary presence matrix
var_matrix = (
    sub
    .assign(present=1)
    .pivot_table(
        index="identifier_position",
        columns="dataset",
        values="present",
        fill_value=0,
        aggfunc="max"
    )
)



# row sum = in how many datasets each variant appears
row_sum = var_matrix.sum(axis=1)

# sort variants high -> low
order = row_sum.sort_values(ascending=False).index
M = var_matrix.loc[order]
row_sum_sorted = row_sum.loc[order]

n_datasets = row_sum_sorted.max()
# convert to percentage
row_sum_percent = row_sum_sorted / n_datasets * 100


fig = plt.figure(figsize=(12, 10))
gs = fig.add_gridspec(nrows=1, ncols=2, width_ratios=[20, 3], wspace=0.05)

ax_hm = fig.add_subplot(gs[0, 0])
ax_side = fig.add_subplot(gs[0, 1], sharey=ax_hm)

# heatmap (no clustering)
sns.heatmap(
    M,
    ax=ax_hm,
    cmap="Blues",
    cbar=False,
    yticklabels=False
)

ax_hm.set_xlabel("")
ax_hm.set_ylabel("RNAseq-unique A->G Variants")
hm_artists = list(ax_hm.collections)  

# --- helper: turn off/on artists for the non-heatmap SVG ---
def set_visible(artists, vis):
    for a in artists:
        a.set_visible(vis)
#### make percentage
bin_size = 100

# bin index for each variant (row)
bin_index = np.arange(len(row_sum_percent)) // bin_size

# mean number of datasets per bin
row_sum_binned = (
    row_sum_percent 
    .groupby(bin_index)
    .mean()
)

# y positions: center of each 10-row block
y = (row_sum_binned.index * bin_size) + bin_size / 2

ax_side.barh(y, row_sum_binned.values, height=bin_size, color="black")

ax_side.set_xlim(0, row_sum_percent.max() + 1)
ax_side.set_ylim(ax_hm.get_ylim())
ax_side.invert_yaxis()

ax_side.set_xlabel("Presence in\ndatasets", fontsize=12)
ax_side.set_xticks(np.arange(0,101,50))
ax_side.set_yticks([])

for spine in ax_side.spines.values():
    spine.set_visible(False)

#find 75th percentile of variant  coverage
threshold = 70  # percent
mask_75 = row_sum_percent >= threshold
last_idx_75 = np.where(mask_75)[0].max()
for ax in [ax_hm, ax_side]:
    ax.axhline(
        y=last_idx_75,
        color="red",
        linestyle="--",
        linewidth=1
    )
    
n_variants_75 = mask_75.sum()
total_variants = len(row_sum_percent)

percent_variants_75 = n_variants_75 / total_variants * 100
label = (
    #f"≥{threshold}% datasets:\n"
    #f"{n_variants_75} variants\n"
    f"{percent_variants_75:.1f}%"
)

ax_hm.text(
    0.0, 0.008,
    label,
    transform=ax_hm.transAxes,
    ha="right",
    va="bottom",
    fontsize=12,
    color = "red",
    rotation = 90
)

ax_side.text(
    1, 0.11,
    '70%',
    transform=ax_side.transAxes,
    ha="right",
    va="bottom",
    fontsize=12,
    color = "red",
)



#find 75th percentile of variant  coverage
threshold = 50  # percent
mask_50= row_sum_percent >= threshold
last_idx_50 = np.where(mask_50)[0].max()
for ax in [ax_hm, ax_side]:
    ax.axhline(
        y=last_idx_50,
        color="orange",
        linestyle="--",
        linewidth=1
    )
    
n_variants_50 = mask_50.sum()
total_variants = len(row_sum_percent)

percent_variants_50 = n_variants_50 / total_variants * 100
label = (
    #f"≥{threshold}% datasets:\n"
    #f"{n_variants_75} variants\n"
    f"{percent_variants_50:.1f}%"
)

ax_hm.text(
    0.0, 0.1,
    label,
    transform=ax_hm.transAxes,
    ha="right",
    va="bottom",
    fontsize=12,
    color = "orange",
    rotation = 90
)

ax_side.text(
    1, 0.18,
    '50%',
    transform=ax_side.transAxes,
    ha="right",
    va="bottom",
    fontsize=12,
    color = "orange",
)


# store current visibilities (optional)
side_vis = ax_side.get_visible()

# hide side axis entirely
ax_side.set_visible(False)


lines_hm = ax_hm.lines
texts_hm = ax_hm.texts

# restore
set_visible(lines_hm, True)
set_visible(texts_hm, True)
ax_side.set_visible(side_vis)

plt.rcParams["svg.fonttype"] = "none"

# hide the heatmap colored cells (QuadMesh)
set_visible(hm_artists, False)

fig.savefig(
    "results/plots/FigS3C.svg",
    format="svg",
    bbox_inches=None,
    pad_inches=0
)

# restore
set_visible(hm_artists, True)


#%% risk score of RNAseq unique variants

dfp = pd.concat(dfs_rnaunique, names=['sample']).reset_index(level='sample').reset_index(drop=True)
dfp = score_small(dfp) 


# WGS support classification
conditions = [
    # ALT observed in WGS
    dfp["DP_WGS_origbam_ALT"] > 0,

    # Position covered by WGS, but only REF is observed
    (dfp["DP_WGS_origbam_REF"] > 0) &
    (dfp["DP_WGS_origbam_ALT"] == 0),

    # Neither REF nor ALT observed
    (dfp["DP_WGS_origbam_REF"] == 0) &
    (dfp["DP_WGS_origbam_ALT"] == 0)
]

choices = [
    "WGS supported",
    "WGS covered, no ALT",
    "WGS not covered"
]

dfp["WGS_support"] = np.select(
    conditions,
    choices,
    default="Other"
)

ag_tc = (
    ((dfp["REF"] == "A") & (dfp["ALT"] == "G")) |
    ((dfp["REF"] == "T") & (dfp["ALT"] == "C"))
)

ga_ct = (
    ((dfp["REF"] == "G") & (dfp["ALT"] == "A")) |
    ((dfp["REF"] == "C") & (dfp["ALT"] == "T"))
)


wgs_ref_only = (
    (dfp["DP_WGS_origbam_REF"] > 0) &
    (dfp["DP_WGS_origbam_ALT"] == 0)
)

dfp["editing_category"] = "Other"

dfp.loc[
    wgs_ref_only & ag_tc,
    "editing_category"
] = "A -> G / T -> C"

dfp.loc[
    wgs_ref_only & ga_ct,
    "editing_category"
] = "G -> A / C -> T"


# Define common bins
bins = np.linspace(
    dfp["normalized_final_score"].min(),
    dfp["normalized_final_score"].max(),
    51
)

# Split variants by editing category
other = dfp.loc[
    dfp["editing_category"] == "Other",
    "normalized_final_score"
].dropna()

ag_tc_scores = dfp.loc[
    dfp["editing_category"] == "A -> G / T -> C",
    "normalized_final_score"
].dropna()

ga_ct_scores = dfp.loc[
    dfp["editing_category"] == "G -> A / C -> T",
    "normalized_final_score"
].dropna()

plt.figure(figsize=(6, 4))

n, bins_out, patches = plt.hist(
    [other, ag_tc_scores, ga_ct_scores],
    bins=bins,
    stacked=True,
    color=[
        "#1BB1AA",
        "lightskyblue",
        "khaki"
    ],
    alpha=0.7,
    label=[
        "Other variants",
        "A → G / T → C",
        "G → A / C → T"
    ]
)

edge_colors = [
    "#1BB1AA",
    "lightskyblue",
    "khaki"
]

for patch_group, edge_color in zip(patches, edge_colors):
    for patch in patch_group:
        if patch.get_height() > 0:
            patch.set_edgecolor(edge_color)
            patch.set_linewidth(1)
            
plt.xlabel("VaCS", fontsize=16)
plt.ylabel("Number of variants (log scale)", fontsize=16)

plt.xticks(fontsize=16)
plt.yticks(fontsize=16)
plt.yscale("log")

plt.legend(
    frameon=False,
    fontsize=10
)

plt.rcParams["svg.fonttype"] = "none"

plt.savefig(
    "results/plots/paper/Fig3G.svg",
    bbox_inches="tight"
)

plt.show()


#%% RNA editing frequency vs VaCS bubble plot

# Keep only candidate RNA-editing events
editing = dfp[
    dfp["editing_category"] != "Other"
].copy()

# Collapse to one row per variant
editing_plot = (
    editing
    .groupby(
        ["identifier_variant", "editing_category"],
        as_index=False
    )
    .agg(
        risk_score=("normalized_final_score", "max"),
        n_samples=("sample", "nunique"),
        gene=("GENEINFO", "first"),
        consequence=("VEP_CONSEQ", "first")
    )
)


# Bin VaCS
editing_plot["VaCS_bin"] = (
    np.floor(editing_plot["risk_score"] / 0.01) * 0.01
)

# Count variants at each VaCS × cell-line-count × category combination
bubble_df = (
    editing_plot
    .groupby(
        ["VaCS_bin", "n_samples", "editing_category"],
        as_index=False
    )
    .size()
    .rename(columns={"size": "n_variants"})
)

bubble_df.head()

category_colors = {
    "A -> G / T -> C": "lightskyblue",
    "G -> A / C -> T": "khaki",
}

plt.figure(figsize=(6, 4))

def bubble_size(n):
    return 8 + 5 * (np.asarray(n) ** 0.6)


for category, color in category_colors.items():

    subset = bubble_df[
        bubble_df["editing_category"] == category
    ]

    plt.scatter(
        subset["VaCS_bin"],
        subset["n_samples"],
        s= bubble_size(subset["n_variants"]),
        color=color,
        edgecolor="black",
        linewidth=0.4,
        alpha=0.7,
        label=category
    )

plt.xlabel("VaCS", fontsize=16)
plt.ylabel("Number of cell lines", fontsize=16)

plt.xticks(fontsize=16)
plt.yticks(fontsize=16)

# Category legend
category_legend = plt.legend(
    frameon=True,
    fontsize=10,
    loc="upper right"
)

for handle in category_legend.legend_handles:
    handle.set_sizes([25])

plt.gca().add_artist(category_legend)

# Bubble-size legend
size_values = [1, 10, 100, 1000]

size_handles = [
    plt.scatter(
        [], [],
        s=bubble_size(n),
        facecolor="white",
        edgecolor="black",
        linewidth=0.5
    )
    for n in size_values
]

plt.legend(
    size_handles,
    [str(n) for n in size_values],
    title="Number of variants",
    frameon=True,
    fontsize=9,
    title_fontsize=9,
    loc="center right"
)
    
plt.rcParams["svg.fonttype"] = "none"

plt.savefig(
    "results/plots/Fig3H.svg",
    bbox_inches="tight"
)

plt.show()