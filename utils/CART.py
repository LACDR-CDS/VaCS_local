#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec  3 11:08:20 2026

@author: rafaella
"""

# %% Imports and working directory

import os
import sys
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

from matplotlib_venn import venn2
from utils.publication_figures_utils import (
    plot_risk_score_distribution_multiplemethods
)

mpl.rcParams.update({
    "svg.fonttype": "none",
    "font.family": "Arial",
    "font.size": 14
})

INPUT_DIR = Path('/results')
OUTPUT_DIR = Path('results/plots')
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# %% Read scored variants

samples = {
    'Starting T cells': 'START_25',
    'CAR-T product': 'CART_25'
}

colors = {
    'Starting T cells': '#51A67D',
    'CAR-T product': '#BD4B87'
}

variants_scored = {}

for label, sample in samples.items():

    path = (
        INPUT_DIR / sample / 'GATK' / 'report'
        / 'all_variants_scored.csv.gz'
    )

    v = pd.read_csv(path, compression='gzip', low_memory=False)

    v['sample'] = sample

    variants_scored[label] = v

    print(f'{label}: {len(v):,} variant records')


# %% Overlapping VaCS distributions

risk_by_sample = {
    label: (
        pd.to_numeric(
            v['normalized_final_score'],
            errors='coerce'
        )
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
        .to_numpy()
    )
    for label, v in variants_scored.items()
}

plot_risk_score_distribution_multiplemethods(
    risk_by_sample,
    list(samples.keys()),
    'VaCS distribution - Product #25',
    colors=colors
)

# %% Variant overlap

variant_sets = {
    label: set(
        v['identifier_variant']
        .dropna()
        .astype(str)
    )
    for label, v in variants_scored.items()
}

start_variants = variant_sets['Starting T cells']
cart_variants = variant_sets['CAR-T product']

shared = start_variants & cart_variants
start_only = start_variants - cart_variants
cart_only = cart_variants - start_variants

union = start_variants | cart_variants

#Venn

fig, ax = plt.subplots(figsize=(6, 5))

venn = venn2(
    subsets=(len(start_only), len(cart_only), len(shared)),
    set_labels=('Starting T cells', 'CAR-T product'),
    set_colors=(
        colors['Starting T cells'],
        colors['CAR-T product']
    ),
    alpha=0.65,
    ax=ax
)

for label in venn.set_labels:
    if label is not None:
        label.set_fontsize(14)
        label.set_color('black')

for label in venn.subset_labels:
    if label is not None:
        label.set_fontsize(16)
        label.set_color('black')
        label.set_text(f'{int(label.get_text()):,}')

ax.set_title('Variant overlap - Product #25', fontsize=16)

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / 'variant_overlap_donor25.svg',
    bbox_inches='tight'
)

plt.show()

#%% PRODUCT #7
# %% Read scored variants

samples = {
    'Starting T cells': 'START_07',
    'CAR-T product': 'CART_07'
}

colors = {
    'Starting T cells': '#51A67D',
    'CAR-T product': '#BD4B87'
}

variants_scored = {}

for label, sample in samples.items():

    path = (
        INPUT_DIR / sample / 'GATK' / 'report'
        / 'all_variants_scored.csv.gz'
    )

    v = pd.read_csv(path, compression='gzip', low_memory=False)

    v['sample'] = sample

    variants_scored[label] = v

    print(f'{label}: {len(v):,} variant records')


# %% Overlapping VaCS distributions

risk_by_sample = {
    label: (
        pd.to_numeric(
            v['normalized_final_score'],
            errors='coerce'
        )
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
        .to_numpy()
    )
    for label, v in variants_scored.items()
}

plot_risk_score_distribution_multiplemethods(
    risk_by_sample,
    list(samples.keys()),
    'VaCS distribution - Product #07',
    colors=colors
)

# %% Variant overlap

variant_sets = {
    label: set(
        v['identifier_variant']
        .dropna()
        .astype(str)
    )
    for label, v in variants_scored.items()
}

start_variants = variant_sets['Starting T cells']
cart_variants = variant_sets['CAR-T product']

shared = start_variants & cart_variants
start_only = start_variants - cart_variants
cart_only = cart_variants - start_variants

union = start_variants | cart_variants

#Venn

fig, ax = plt.subplots(figsize=(6, 5))

venn = venn2(
    subsets=(len(start_only), len(cart_only), len(shared)),
    set_labels=('Starting T cells', 'CAR-T product'),
    set_colors=(
        colors['Starting T cells'],
        colors['CAR-T product']
    ),
    alpha=0.65,
    ax=ax
)

for label in venn.set_labels:
    if label is not None:
        label.set_fontsize(14)
        label.set_color('black')

for label in venn.subset_labels:
    if label is not None:
        label.set_fontsize(16)
        label.set_color('black')
        label.set_text(f'{int(label.get_text()):,}')

ax.set_title('Variant overlap - Product #07', fontsize=16)

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / 'variant_overlap_donor07.svg',
    bbox_inches='tight'
)

plt.show()