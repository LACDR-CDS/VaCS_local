#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Sep 29 11:31:16 2023

This script shows how the variant annotation database was created, but does not need to be re-run, as users can download the json directly. 

@author: rafaella
"""

import pandas as pd
import gzip
from functools import reduce
import os
import tqdm
import numpy as np
from selenium import webdriver
from selenium.webdriver.common.by import By
from interruptingcow import timeout
import subprocess
from collections import defaultdict
import time
import re
import tarfile
import pickle
import mygene
from utils.miscellaneous import downloadFileFromURL


#Get a dictionary which maps the NCBI annotation to  'chr1', 'chr2' 
with open('data/resources/chromAliases.pickle', 'rb') as handle:
    chrsDict  = pickle.load(handle)

#Inverse annotations to point to NCBI annotation
chrsDict_inverse= {}
for key, value in chrsDict .items():
    chrsDict_inverse[value] = key

##Rename keys to remove the 'chr' string
adapted_chrsDict_inverse = {key[3:]: value for key, value in chrsDict_inverse.items()}


#%%
#########   ALPHAMISSENSE 
#Predictions for all possible single nucleotide missense variants (71M) from 19k human protein-coding genes (canonical transcripts)


# #Download file from source if not already downloaded 
if ('AlphaMissense_hg38.tsv.gz') not in os.listdir ('data/resources'):
    downloadFileFromURL('https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz', 
                        'data/resources')

# #Read the AlphaMissense mutation database into a dataframe
pathToAlphaMissense = 'data/resources/AlphaMissense_hg38.tsv.gz'
with gzip.open(pathToAlphaMissense, 'rb') as file:
  AlphaMissenseAnnotations = pd.read_csv(file, delimiter = '\t', skiprows = 3)

#Empty list to add indices of cancer panel gene mutations
AlphaMissenseAnnotations.drop ([ 'genome', 'uniprot_id', 'transcript_id'], axis=1, inplace = True)
#rename chromosome with NCBI annotation
AlphaMissenseAnnotations['#CHROM'] = AlphaMissenseAnnotations['#CHROM'].replace(chrsDict_inverse)
    
#rename columns
AlphaMissenseAnnotations = AlphaMissenseAnnotations.rename(columns={"#CHROM": 'chrom', "POS": "pos", 
                                                                    "REF": 'ref', 'ALT':'alt', 
                                                                    "am_pathogenicity": 'AlphaMissense_Score',
                                                                    "am_class": 'AlphaMissense_Pathogenicity'})

# #Save subset in csv
pathToAlphaMissense= 'data/resources/AlphaMissenseMutations2.csv.gz'
AlphaMissenseAnnotations.to_csv(pathToAlphaMissense, index = False, compression = 'gzip')

#%%
####### INTOGEN - downloads from the website

pathToDownloads = os.path.join('/home', os.listdir('/home')[0], 'Downloads')

op = webdriver.ChromeOptions()
#op.add_argument('headless')
driver = webdriver.Chrome(options=op)
driver.implicitly_wait(30)


#Download table with cancer types and cohorts
driver.get('https://www.intogen.org/search#release:table')
driver.find_element(By.CSS_SELECTOR,'#release-data_wrapper > div.dt-buttons > button > span > span').click()
time.sleep(5)

#Extract all cancer types
pathToCancerTable = pathToDownloads + '/IntOGen-Release.tsv'
cancerTable = pd.read_csv(pathToCancerTable, sep='\t')
cancerTypes = np.unique(cancerTable['Cancer type']).tolist()

#Read abbreviations of cancer types into dictionary
cancerAbbreviations = pd.read_excel('data/resources/cancerTypes.xlsx')
cancerAbbreviationsDict = dict(zip(cancerAbbreviations.cancer, cancerAbbreviations.abbreviation))

#Download table with list of genes
driver = webdriver.Chrome(options=op)
driver.implicitly_wait(30)
driver.get('https://www.intogen.org/search#driver-genes:table')
driver.find_element(By.CSS_SELECTOR,'#genes-table_wrapper > div.dt-buttons > button > span > span').click()
time.sleep(5)

#Extract all gene names
pathToGeneTable = pathToDownloads + '/IntOGen-DriverGenes.tsv'
geneTable = pd.read_csv(pathToGeneTable, sep='\t')
geneNamesIG= np.unique(geneTable['Symbol']).tolist()
#geneNamesIG = geneNamesIG.extend(cancerPanelGenes)

#Iterate over each combination and download file
driver = webdriver.Chrome(options=op)
driver.implicitly_wait(15)
for geneName in tqdm.tqdm(geneNamesIG):
    for cancerType in cancerTypes:
        driver.get('https://www.intogen.org/search?gene=%s&cancer=%s#distribution:table' %(geneName, cancerAbbreviationsDict[cancerType]))
        try:
            try:
                with timeout(3, exception = RuntimeError)  :
                    driver.find_element(By.CSS_SELECTOR,'#distribution-data_wrapper > div.dt-buttons > button > span > span').click()
                    time.sleep(2)
            except RuntimeError:
                pass
        except:
            try:
                with timeout(3, exception = RuntimeError)  :
                    driver.find_element(By.CSS_SELECTOR,'#distribution-data_wrapper > div.dt-buttons > button > span > span').click()
                    time.sleep(2)
            except RuntimeError:
                pass


    #Save files into a dataframe
    filenames = [os.path.join('/home', os.listdir('/home')[0], 'Downloads', file) for file in os.listdir(os.path.join('/home', os.listdir('/home')[0], 'Downloads')) if file.startswith('IntOGen-Distribution')]
    intoGenMutations = pd.DataFrame()
    #Iterate over every file
    for file in filenames:
        #Read into a dataframe
        mutationDF = pd.read_csv(file, sep='\t')
        mutationDF['cancer'] = [k for k, v in cancerAbbreviationsDict.items() if v == file.split('-')[-1].split('.tsv')[0]][0]
        #Concatenate to big dataframe
        intoGenMutations = pd.concat ([intoGenMutations, mutationDF])
        #Remove file
        command = "rm {}".format(file)
        subprocess.check_call(command, shell=True)
        
    #Save into a dataframe
    intoGenMutations.to_csv('data/resources/intogen/intoGen' + geneName +'.csv')

#Combine all genes into a dataframe
intoGenMutations = pd.DataFrame()
pathToIntoGenFolder = 'data/resources/intogen'
for file in os.listdir(pathToIntoGenFolder):
    geneDF = pd.read_csv(os.path.join(pathToIntoGenFolder, file), index_col=0)
    geneDF['gene'] = file.split('.')[0].split('intoGen')[1]
    intoGenMutations = pd.concat ([intoGenMutations, geneDF])

intoGenMutations = intoGenMutations.reset_index(drop = True)
dictMutations = defaultdict(int)

#Extract the mutation location 
for i in range(len(intoGenMutations)):
    mutInfo = intoGenMutations.iloc[i][0]
    (chrom, pos) = mutInfo.split(":")[0:2]
    (ref, alt) = mutInfo.split(":")[-1].split('>')[0:2]
    dictMutations[i] = {'chrom': chrom, 'pos': pos, 'ref' : ref, 'alt' : alt}

intoGenMutations = pd.concat([intoGenMutations.reset_index(drop = True), pd.DataFrame.from_dict(dictMutations, orient = 'index')], axis = 1)
intoGenMutations = intoGenMutations.rename(columns={'Consequence': 'intOGen_variantType',
                                                    'cancer': 'intOGen_Cancer',
                                                    'Driver':'intOGen_DriverPrediction'})

intoGenMutations = intoGenMutations.drop(['Mutation (GRCh38)', 'Protein Position', 
                                          'Samples', 'Samples (%)', 'Driver score'], axis = 1)
#Combine the cancers
intoGenMutationsGrouped = intoGenMutations.groupby(intoGenMutations.columns.difference(['intOGen_Cancer']).tolist(), as_index=False).agg(', '.join).reset_index(drop = True)

#Add information about passenger and driver into the cancer column
intoGenMutationsGrouped ['intOGen_Cancer'] = intoGenMutationsGrouped.apply(lambda row: f"{row['intOGen_DriverPrediction']}: {row['intOGen_Cancer']}" if row['intOGen_DriverPrediction'] != 'Not assessed' else row['intOGen_Cancer'], axis=1)
intoGenMutationsGrouped  = intoGenMutationsGrouped.drop(['intOGen_DriverPrediction'], axis = 1)

#Group again the cancers
intoGenMutationsGroupedFinal = intoGenMutationsGrouped.groupby(intoGenMutationsGrouped.columns.difference(['intOGen_Cancer']).tolist(), as_index=False).agg('; '.join).reset_index(drop = True)


# Replace the values in the '#CHROM' column using the adapted dictionary
intoGenMutationsGroupedFinal['chrom'] = intoGenMutationsGroupedFinal['chrom'].replace(adapted_chrsDict_inverse)

# #Save into a dataframe
intoGenMutationsGroupedFinal.to_csv('data/resources/intogenMutations.csv.gz', index = False,  compression = 'gzip')

#%% 

# ######## CLINVAR

if 'variant_summary.txt.gz' not in os.listdir ('data/resources'):
    downloadFileFromURL('https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz',
                       'data/resources')

pathToClinVar = 'data/resources/variant_summary.txt.gz'
clinVarDataset = pd.read_csv(pathToClinVar , compression = 'gzip', delimiter = '\t')
#Extract only annotations on reference h38
clinVarDataset = clinVarDataset[clinVarDataset.Assembly == 'GRCh38']
#Keep only columns of interest
columnsToKeep = ['GeneSymbol', 'ChromosomeAccession', 'Start',  'Type', 'ReferenceAlleleVCF',
                  'AlternateAlleleVCF', 'ClinicalSignificance', 'PhenotypeList', 'OtherIDs']
clinVarDataset = clinVarDataset[columnsToKeep]
#Rename columns
clinVarDataset = clinVarDataset.rename(columns={'GeneSymbol':'gene',
                                                    'ChromosomeAccession':'chrom', 
                                                    'Start':'pos', 
                                                    'ReferenceAlleleVCF': 'ref',
                                                    'AlternateAlleleVCF': 'alt', 
                                                    'Type' :'ClinVar_variantType',
                                                    'ClinicalSignificance' :'ClinVar_Pathogenicity',
                                                    'PhenotypeList': 'ClinVar_Phenotype',
                                                    'OtherIDs': 'ClinVar_VariationIDs'})
clinVarDataset = clinVarDataset.reset_index(drop=True)
		
#Save df to excel
clinVarDataset.to_csv('data/resources/clinVarMutations.csv.gz', index = False,  compression = 'gzip')


#%%
# ######### COSMIC
# Need to download the datasets manually because it needs an account! 
#download page: https://cancer.sanger.ac.uk/cosmic/download/cosmic/v99/cancergenecensus
#In this script, we use v99 and GRCh38 versions of the files 

#Extract the tsv datasets from tar files
pathToCosmicDiseaseTar = 'data/resources/Cosmic_Classification_Tsv_v99_GRCh38.tar'
tar = tarfile.open(pathToCosmicDiseaseTar)
tar.extractall(path = 'data/resources', members=[x for x in tar.getmembers() if '.tsv.' in x.name])

pathToCosmicMutantsTar = 'data/resources/Cosmic_MutantCensus_Tsv_v99_GRCh38.tar'
tar = tarfile.open(pathToCosmicMutantsTar)
tar.extractall(path = 'data/resources', members=[x for x in tar.getmembers() if '.tsv.' in x.name])

pathToCosmicGenesTar = 'data/resources/Cosmic_CancerGeneCensus_Tsv_v99_GRCh38.tar'
tar = tarfile.open(pathToCosmicGenesTar)
tar.extractall(path = 'data/resources', members=[x for x in tar.getmembers() if '.tsv.' in x.name])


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
#Save df to excel
CosmicMutations.to_csv('data/resources/CosmicMutations.csv.gz', index = False,  compression = 'gzip')
#%%
#########  COMBINE DATASETS

#Paths to datasets
pathToIntoGen = 'data/resources/intogenMutations.csv.gz'
pathToAlphaMissense = 'data/resources/AlphaMissenseMutations2.csv.gz'
pathToClinVar = 'data/resources/clinVarMutations.csv.gz'
pathToCosmic = 'data/resources/CosmicMutations.csv.gz'

#Read datasets into pandas
intoGenMutations = pd.read_csv(pathToIntoGen, compression = 'gzip')
AlphaMissenseMutations = pd.read_csv(pathToAlphaMissense, compression = 'gzip')
clinVarMutations = pd.read_csv(pathToClinVar, compression = 'gzip')
CosmicMutations = pd.read_csv(pathToCosmic, compression = 'gzip')

#List of which dataframes to merge
dataFrames = [intoGenMutations, clinVarMutations, CosmicMutations]

#Merge  dataframes by mutation position, ref and alt and gene
mutationsIntermediate =  reduce(lambda  left,right: pd.merge(left,right, on=['chrom', 'pos', 'ref', 'alt', 'gene'], 
                                                how='outer'), dataFrames).reset_index(drop=True)
mutationsIntermediate = mutationsIntermediate.drop_duplicates().reset_index(drop=True)

#Merge with AlphaMissense, which does not have a gene annotation
#Merge  dataframes by mutation position, ref and alt and gene
mutations =  reduce(lambda  left,right: pd.merge(left,right, on=['chrom', 'pos', 'ref', 'alt'], 
                                                how='outer'), [mutationsIntermediate, 
                                                               AlphaMissenseMutations]).reset_index(drop=True)
mutations = mutations.drop_duplicates().reset_index(drop=True)
del mutationsIntermediate


#Rearrange columns
cols = ['chrom', 'pos', 'ref', 'alt', 'gene']
extraCols= mutations.columns.difference(cols).tolist()
dfCols = cols + extraCols
mutations = mutations[dfCols]

#Keep only SNPs
# mask = (mutations['ref'].str.len() == 1) & (mutations['alt'].str.len() == 1) & (mutations['ref'] != '-') & (mutations['alt'] != '-')
# mutations = mutations[mask]

#Save df
if not os.path.exists('data/resources/annotationFiles'):
    os.makedirs('data/resources/annotationFiles')
mutations.to_csv('data/resources/annotationFiles/variantDB.csv.gz', compression = 'gzip')


#%%

##make json
import json
import math

variantDB = pd.read_csv('data/resources/annotationFiles/variantDB.csv.gz', compression = 'gzip', index_col=0)
#Remove CNVs or large deletions/insertions without a clear starting position
variantDB = variantDB[variantDB['ref'].notnull()]
variantDB = variantDB[variantDB['ref'] != 'na']


def remove_duplicates(phenotype):
    items = str(phenotype).split(', ')
    unique_items = []
    [unique_items.append(item) for item in items if item not in unique_items]
    return ', '.join(unique_items)

# Apply the function to the specific column
variantDB['Cosmic_Phenotype'] = variantDB['Cosmic_Phenotype'].apply(remove_duplicates)

# Initialize the nested dictionary
nested_dict = {}

# Fill the nested dictionary with data from the DataFrame
for _, row in tqdm.tqdm(variantDB.iterrows(), total = len(variantDB)):
    chrom = chrsDict[row['chrom']]
    pos = row['pos']
    ref = row['ref']
    alt = row['alt']
    
    # Create the nested structure if it doesn't exist
    if chrom not in nested_dict:
        nested_dict[chrom] = {}
    if pos not in nested_dict[chrom]:
        nested_dict[chrom][pos] = {}
    if ref not in nested_dict[chrom][pos]:
        nested_dict[chrom][pos][ref] = {}
    if alt not in nested_dict[chrom][pos][ref]:
        nested_dict[chrom][pos][ref][alt] = {}
    
    # Assign the rest of the data
    inner_dict =  {
        'gene': row['gene'],
        'AlphaMissense_Pathogenicity': row['AlphaMissense_Pathogenicity'],
        'AlphaMissense_Score': row['AlphaMissense_Score'],
        'ClinVar_Pathogenicity': row['ClinVar_Pathogenicity'],
        'ClinVar_Phenotype': row['ClinVar_Phenotype'],
        'ClinVar_VariationIDs': row['ClinVar_VariationIDs'],
        'ClinVar_variantType': row['ClinVar_variantType'],
        'Cosmic_GeneCensusTier': row['Cosmic_GeneCensusTier'],
        'Cosmic_MutationID': row['Cosmic_MutationID'],
        'Cosmic_Phenotype': row['Cosmic_Phenotype'],
        'Cosmic_somaticStatus': row['Cosmic_somaticStatus'],
        'Cosmic_variantType': row['Cosmic_variantType'],
        'intOGen_Cancer': row['intOGen_Cancer'],
        'intOGen_variantType': row['intOGen_variantType']
    }
    
    # Filter out keys with None values
    filtered_inner_dict = {k: v for k, v in inner_dict.items() if v is not None and not (isinstance(v, float) and math.isnan(v))}
    
    nested_dict[chrom][pos][ref][alt] = filtered_inner_dict

# Convert the nested dictionary to a JSON string
json_output = json.dumps(nested_dict, indent=4)
# Write the JSON string to a file
with open('data/resources/annotationFiles/variantDB_new.json', 'w') as json_file:
    json_file.write(json_output)
    