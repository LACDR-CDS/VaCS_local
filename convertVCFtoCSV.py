#!/usr/bin/env python3
import argparse
import json
import pickle
from pathlib import Path
import pandas as pd
from utils.vcfConversion import convertAnnotatedVCFtoDF
from utils.geneResolution import resolve_genes

def main():
    p=argparse.ArgumentParser()
    p.add_argument('vcf',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--gtf-pickle',type=Path,default=Path('data/resources/gtfDictNCBI_new.pickle'))
    p.add_argument('--census',type=Path,default=Path('data/resources/Cosmic_CancerGeneCensus_v99_GRCh38.tsv.gz'))
    p.add_argument('--annotation-json',type=Path,default=Path('data/resources/annotationFiles/variantDB_new.json'))

    p.add_argument('--min-depth',type=int,default=10)
    args=p.parse_args()
    with args.gtf_pickle.open('rb') as f: gtf=pickle.load(f)
    census=pd.read_csv(args.census,sep='\t',compression='infer')

    # Load annotation dictionary
    with args.annotation_json.open('r') as f:
        annotDict = json.load(f)

    df = convertAnnotatedVCFtoDF(args.vcf, annotDict)

    # Convert DP to numeric
    df['DP'] = pd.to_numeric(df['DP'], errors='coerce')

    # Create variant identifier
    df['identifier_variant'] = (
        df['CHROM'].astype(str) + '_' +
        df['POS'].astype(str) + '_' +
        df['REF'].astype(str) + '_' +
        df['ALT'].astype(str)
    )

    if 'DP' not in df: raise ValueError('VCF has no DP field; cannot apply depth filter')
    df=df[df.DP.ge(args.min_depth)].copy()
    df=df.drop_duplicates('identifier_variant').reset_index(drop=True)
    df=resolve_genes(df,gtf,census)

    args.output.parent.mkdir(parents=True,exist_ok=True)
    df.to_csv(args.output,index=False)
    print(f'Saved {len(df):,} variants to {args.output}')

if __name__=='__main__': main()
