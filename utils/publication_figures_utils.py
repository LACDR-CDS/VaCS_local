
import pandas as pd 
import tqdm
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

base_colors = {
    'WGS': '#6D91CB',
    'exomeSeq': '#F37B8F',
    'RNAseq': '#1BB1AA',
    'Exonic': '#8FD1BC',
    'Intronic': '#AFA4CD',
    'Intergenic': '#FBB463'
    }

def plot_risk_score_distribution_multiplemethods(risk_by_method, methods, title):
    ''' Plot the VaCS distribution for an input dictionary (risk_by_method) for the
        methods specified in the list.
        e.g. risk_by_method['RNAseq']
    '''

    plt.figure(figsize=(6, 4))
    bins = 50
    
    base_colors = {
        'WGS': '#496799',
        'exomeSeq': '#F37B8F',
        'RNAseq': '#1BB1AA',
        'Exonic': '#8FD1BC',
        'Intronic': '#AFA4CD',
        'Intergenic': '#FBB463'
        }


    # global bins shared by all methods
    all_data = np.concatenate([risk_by_method[m] for m in methods if len(risk_by_method[m])])
    shared_bins = np.histogram_bin_edges(all_data, bins=bins)

    for m in methods:
        data = risk_by_method[m]
        
        plt.hist(
           data,
           bins=bins,
           alpha=0.25,
           edgecolor=base_colors[m],
           linewidth = 0.5,
           color=base_colors[m]
       )
        
        plt.hist(
            data,
            bins=shared_bins,
            histtype='step',     # only outline
            linewidth=1.5,       # thicker lines
            label=m,
            alpha = 0.8,
            color=base_colors[m],
            log=True             # equivalent to plt.yscale("log")
        )

    plt.xlabel("Risk score", fontsize=16)
    plt.ylabel("Number of variants (log scale)", fontsize=16)

    plt.xticks(fontsize=16)
    plt.yticks(fontsize=16)

    plt.title(f"Risk score distribution by method\n(sample: {title})", fontsize=16)

    plt.legend(fontsize=14)

    plt.tight_layout()

    plt.savefig(f'results/plots/paper/risk_scores_{title}.svg')
    plt.show()