#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat May 30 15:35:24 2026

@author: rafaella
"""

import pandas as pd
from collections import defaultdict
import tqdm
import os
from utils.variantScoring import score_small

datasets = ['ERR030873', 'ERR030872', 'ERR030887', 'ERR030878', 'ERR030886']

#load variants
dfs = defaultdict(lambda: defaultdict(lambda: defaultdict()))


for key in tqdm.tqdm(datasets):
    #Create identifiers for position: CHROM_POS_REF, and variant: CHROM_POS_REF_ALT
    if os.path.exists(f'results/{key}'):
        #All variants
        df = pd.read_csv(os.path.join ('results', key, 'allAnnotated.csv'), index_col=0, low_memory = False)
        if 'GATK' in df.columns:
            df = df[df.GATK == 1] #keep only GATK
        df['identifier_position'] = df['CHROM'].astype(str) + '-' + df['POS'].astype(str) + '-' + df['REF']
        df['identifier_variant'] = df['CHROM'].astype(str) + '-' + df['POS'].astype(str) + '-' + df['REF'] + '-' + df['ALT']
        #Remove duplicated variant entries
        ident = pd.DataFrame(df).drop_duplicates(subset='identifier_variant', keep="first").reset_index(drop=True)
        dfs[key]= ident    
    else:
        print('\n\n no results for ', key)
    
for key in tqdm.tqdm(dfs.keys()):
        dfs[key]= dfs[key][dfs[key]['DP_GATK'] >=10]
        
#%%
variants_scored = defaultdict()

for key in tqdm.tqdm(datasets):
    print (key)
    try:
        variants_scored[key]= pd.read_csv(f'results/{key}/scored_variants_smallscore.csv.gz', compression = 'gzip', index_col = 0) 
    except FileNotFoundError: 
        
        v = dfs[key].copy()
        v = score_small(v)    
        v = v[['CHROM', 'POS', 'REF', 'ALT','identifier_position',
        'identifier_variant', 'score_pathogenicity', 'score_location',
        'gene_score', 'vep_score', 'final_score', 'normalized_final_score']]
        
        v.to_csv ( f'results/{key}/scored_variants_smallscore.csv.gz', compression = 'gzip')
        
#%%

rows = []

for sample in tqdm.tqdm(datasets):                      
        v = pd.read_csv(f'results/{sample}/scored_variants_smallscore.csv.gz', compression = 'gzip', index_col = 0)   
        v["sample"] = sample
        v["variant"] = v["identifier_variant"]
        v["risk_score"] = v["normalized_final_score"]  
        gene_df = (
            dfs[sample][["identifier_variant", "GENEINFO"]]
            .drop_duplicates()
        )
        
        v = v.merge(
            gene_df,
            on="identifier_variant",
            how="left"
        )
        
        v.rename(columns={"GENEINFO": "gene"}, inplace=True)
        v["method"] = 'RNAseq'
        rows.append(v[["sample", "method", "variant", "risk_score", "gene"]])

all_variants = pd.concat(rows, ignore_index=True)
all_variants.to_csv('tissue_vars.csv.gz', compression = 'gzip')
