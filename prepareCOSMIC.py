#!/usr/bin/env python3
"""Integrate locally licensed COSMIC v99 GRCh38 into the public VaCS JSON."""
import argparse
import json
import os
import pickle
import shutil
import tarfile
from pathlib import Path
import pandas as pd

R = Path('data/resources')
A = R / 'annotationFiles'

def extract_inputs():
    for name in ('Classification', 'MutantCensus', 'CancerGeneCensus'):
        target = R / f'Cosmic_{name}_v99_GRCh38.tsv.gz'
        if target.is_file():
            continue
        archive = R / f'Cosmic_{name}_Tsv_v99_GRCh38.tar'
        with tarfile.open(archive) as tar:
            matches = [m for m in tar.getmembers() if m.isfile() and Path(m.name).name == target.name]
            if len(matches) != 1:
                raise ValueError(f'Expected exactly one {target.name} in {archive}')
            tmp = target.with_suffix('.tmp')
            with tar.extractfile(matches[0]) as src, tmp.open('wb') as dst:
                shutil.copyfileobj(src, dst)
            tmp.replace(target)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    output = A / 'variantDB_new.json'
    if output.exists() and not args.force:
        raise SystemExit(f'{output} exists; use --force to rebuild explicitly')
    public_db = A / "variantDB_public.json"
    if not public_db.is_file():
        raise SystemExit(f"Missing {public_db}. Download the public annotation database using README Section 1 before running this script.")
    extract_inputs()
    with (R / 'chromAliases.pickle').open('rb') as f:
        chrsDict = pickle.load(f)
    adapted_chrsDict_inverse = {v[3:]: k for k, v in chrsDict.items()}
    #Read the files
    pathToCosmicDiseaseClassification = 'data/resources/Cosmic_Classification_v99_GRCh38.tsv.gz'
    pathToCosmicMutantCensus = 'data/resources/Cosmic_MutantCensus_v99_GRCh38.tsv.gz'
    pathToCosmicGeneCensus = 'data/resources/Cosmic_CancerGeneCensus_v99_GRCh38.tsv.gz'

    #Read into dataframes
    CosmicMutations = pd.read_csv(pathToCosmicMutantCensus, compression = 'gzip', sep = '\t', index_col= 0)
    CosmicGenes = pd.read_csv(pathToCosmicGeneCensus, compression = 'gzip', sep = '\t', index_col= 0)
    CosmicDiseases = pd.read_csv(pathToCosmicDiseaseClassification, compression = 'gzip', sep = '\t', index_col= 0)
    CosmicMutations = CosmicMutations.reset_index()


    #Extract only relevant columns
    CosmicMutations = CosmicMutations[['GENE_SYMBOL', 'CHROMOSOME', 'GENOME_START',
                                        'GENOMIC_WT_ALLELE','GENOMIC_MUT_ALLELE',
                                        'MUTATION_DESCRIPTION','COSMIC_PHENOTYPE_ID',
                                        'LEGACY_MUTATION_ID', 'MUTATION_SOMATIC_STATUS']]

    #Add census tier to genes
    CosmicGenes = CosmicGenes.reset_index()
    CosmicMutations = pd.merge(CosmicMutations, CosmicGenes[['GENE_SYMBOL', 'TIER']], on = ['GENE_SYMBOL'])


    ### Combine histology information for each disease into one column

    # Get the columns that contain 'HISTOLOGY' in their name
    column_names = [col for col in CosmicDiseases.columns if 'HISTOLOGY' in col]
    column_names.extend([col for col in CosmicDiseases.columns if 'SITE' in col])
    # Create a new column 'Phenotype' with empty strings
    CosmicDiseases['Cosmic_Phenotype'] = ''
    # Iterate through the rows and concatenate non-NaN values in 'DiseaseName'
    for index, row in CosmicDiseases.iterrows():
        disease_names = [row[col] for col in column_names if not row[col] == 'NS']
        if disease_names:
            CosmicDiseases.at[index, 'Cosmic_Phenotype'] = ', '.join(disease_names)
    # Create a dictionary that point from the pathology ID to the diseases
    CosmicDiseases=  CosmicDiseases['Cosmic_Phenotype'].reset_index()
    #Merge into dataframe
    CosmicMutations = pd.merge(CosmicMutations, CosmicDiseases, on = ['COSMIC_PHENOTYPE_ID'])
    #Drop the PHENOTYPE ID column
    CosmicMutations = CosmicMutations.drop(['COSMIC_PHENOTYPE_ID'], axis = 1)

    #rename the columns
    CosmicMutations = CosmicMutations.rename(columns = {'GENE_SYMBOL': 'gene',
                                                        'CHROMOSOME': 'chrom',
                                                        'GENOME_START': 'pos',
                                                        'MUTATION_DESCRIPTION': 'Cosmic_variantType',
                                                        'MUTATION_SOMATIC_STATUS': 'Cosmic_somaticStatus',
                                                        'GENOMIC_WT_ALLELE': 'ref', 
                                                        'GENOMIC_MUT_ALLELE': 'alt',
                                                        'LEGACY_MUTATION_ID': 'Cosmic_MutationID',
                                                        'TIER': 'Cosmic_GeneCensusTier'})


    CosmicMutations = CosmicMutations.dropna(subset=['chrom', 'pos'])
    CosmicMutations[ 'pos'] = CosmicMutations['pos'].astype(int).copy()
    #Rename chromosomes to NCBI annotation
    CosmicMutations['chrom'] = CosmicMutations['chrom'].astype(str).str.split('.').str[0]
    CosmicMutations['chrom'] = CosmicMutations['chrom'].replace(adapted_chrsDict_inverse)


    #Remove mutations with no phenotype
    CosmicMutations = CosmicMutations[CosmicMutations['Cosmic_Phenotype'].notnull()]
    #Concatenate phenotypes found in the same mutation
    CosmicMutations = CosmicMutations.groupby(CosmicMutations.columns.difference(['Cosmic_Phenotype']).tolist(), as_index=False).agg(', '.join).reset_index(drop = True)

    # Merge at the same chromosome/position/REF/ALT level as the original JSON.
    with (A / 'variantDB_public.json').open() as f:
        db = json.load(f)
    fields = ['Cosmic_GeneCensusTier', 'Cosmic_MutationID', 'Cosmic_Phenotype',
              'Cosmic_somaticStatus', 'Cosmic_variantType']
    for row in (r._asdict() for r in CosmicMutations.itertuples(index=False)):
        if pd.isna(row['ref']) or row['ref'] == 'na' or pd.isna(row['alt']):
            continue
        chrom = chrsDict[row['chrom']]
        leaf = db.setdefault(chrom, {}).setdefault(str(int(row['pos'])), {}).setdefault(str(row['ref']), {}).setdefault(str(row['alt']), {})
        if pd.notna(row['gene']):
            leaf.setdefault('gene', row['gene'])
        for field in fields:
            if pd.notna(row[field]):
                value = row[field]
                if field == 'Cosmic_Phenotype':
                    value = ', '.join(dict.fromkeys(str(value).split(', ')))
                leaf[field] = value
    tmp = output.with_suffix('.tmp')
    with tmp.open('w') as f:
        json.dump(db, f, allow_nan=False, separators=(',', ':'))
    os.replace(tmp, output)
    print(f'Created {output}')

if __name__ == '__main__':
    main()
