#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
from utils.variantScoring import score_small, weights_from_env

def main():
    p=argparse.ArgumentParser()
    p.add_argument('input',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--census',type=Path,default=Path('data/resources/Cosmic_CancerGeneCensus_v99_GRCh38.tsv.gz'))
    args=p.parse_args()
    df=pd.read_csv(args.input,low_memory=False)
    census=pd.read_csv(args.census,sep='\t',compression='infer')
    df=score_small(df,census,weights_from_env()).sort_values('normalized_final_score',ascending=False)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    df.to_csv(args.output,index=False,compression='infer')
    print(f'Scored {len(df):,} variants: {args.output}')
if __name__=='__main__': main()