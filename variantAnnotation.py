#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Mar 13 15:39:51 2024

@author: rafaella
"""
import os, shutil
import sys
import json
import subprocess
import pickle
import pandas as pd
import re
from cyvcf2 import VCF, Writer
from utils.annotationFunctions import createGTFdict, annotate_vcf, annotate_vcf_parallel

#Read input variabls
pathToVariants = sys.argv[1]
projectName = sys.argv[2]
nCores = sys.argv[3]
folder = sys.argv[4]

#Define output directory
pathToOutputDir = os.path.join ('results', projectName, folder)
    

#%%

### Read annotation files
#Get dictionary with all annotations from the gtf file;
try:
    with open('data/resources/gtfDictNCBI_new.pickle', 'rb') as handle:
        gtfDict = pickle.load(handle)
except FileNotFoundError: #if the file hasn't been generated yet
    print ('GTF dictionary not found. Generating it..')
    #Read gtf file
    gtfFile = "data/resources/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf"
    #Create a dictionary of all genes 
    gtfDict = createGTFdict (gtfFile)
    with open('data/resources/gtfDictNCBI_new.pickle', 'wb') as handle:
        pickle.dump({k:v for k, v in gtfDict.items()}, handle)
        
        
print ('Loading dictionary with variant annotations...')
#JSON file with pathogenicity annotations
pathToAnnotDict = 'data/resources/annotationFiles/variantDB_new.json'
f = open(pathToAnnotDict)
annotDict = json.load(f)


    
pathToVariants =  pathToOutputDir +'/variants.vcf.gz'
#Merge back the files
pathToOutputVCF = pathToOutputDir +'/variants_annotated.vcf.gz'

#Add position relative to gene and pathogenicity annotation
annotate_vcf(pathToVariants, gtfDict, annotDict)
#annotate_vcf_parallel(pathToVariants, gtfDict, annotDict, pathToOutputVCF)

#%%
###### VEP 
vep_args = [
    "--species", "homo_sapiens",
    "--assembly", "GRCh38",
    "--cache",
    "--offline",
    "--fork", str(nCores),
    "--force_overwrite",
    "--dir_cache", "/opt/vep/.vep"
]

if os.environ.get("VACS_VEP_MODE") == "direct":

    # VEP is installed inside the VaCS Docker image
    command = [
        "vep",
        "-i", pathToOutputVCF,
        "-o", os.path.join(pathToOutputDir, "vep_output.txt")
    ] + vep_args

else:

    # Local VaCS installation: run VEP through its own Docker image
    command = [
        "docker", "run", "--rm",
        "-u", f"{os.getuid()}:{os.getgid()}",
        "-v", f"{os.path.expanduser('~')}/.vep:/opt/vep/.vep",
        "-v", f"{os.getcwd()}/results:/results",
        "ensemblorg/ensembl-vep:release_115.0",
        "vep",
        "-i", f"/{pathToOutputVCF}",
        "-o", f"/{pathToOutputDir}/vep_output.txt"
    ] + vep_args

subprocess.check_call(command)
pathToVEPoutput = pathToOutputDir + '/vep_output.txt'

# 1. Read VEP output (tab-separated, skip header/comment lines)
vep = pd.read_csv(
    pathToVEPoutput,
    sep='\t',
    comment='#',   # ignore lines starting with '#'
    header=None
)

# 2. Set column names (adjust if your file has fewer/more columns)
vep.columns = [
    'Uploaded_variation', 'Location', 'Allele', 'Gene', 'Feature',
    'Feature_type', 'Consequence', 'cDNA_position', 'CDS_position',
    'Protein_position', 'Amino_acids', 'Codons', 'Existing_variation', 'Extra'
]

# 3. Extract IMPACT from the 'Extra' column
vep['IMPACT'] = vep['Extra'].str.extract(r'IMPACT=([^;]+)', expand=False)

# 4. Keep only what we need
vep = vep[['Uploaded_variation', 'Consequence', 'IMPACT']]

# 5. Build a key that matches your VCF
# Example: 'chr1_14522_G/A'
if '/' in vep['Uploaded_variation'].loc[0]:
    vep['var_key'] = vep['Uploaded_variation']
elif '-' in vep['Uploaded_variation'].loc[0]:
    parts = vep['Uploaded_variation'].str.rsplit('-', n=3, expand=True)

    vep['var_key'] = (
        parts[0] + '_' +
        parts[1] + '_' +
        parts[2] + '/' +
        parts[3]
    )
# ---- OPTION: collapse all impacts & consequences per variant ----

def collapse_unique(series):
    return ",".join(sorted(set(series.dropna())))
impact_rank = {'HIGH': 3, 'MODERATE': 2, 'LOW': 1, 'MODIFIER': 0}
vep['impact_score'] = vep['IMPACT'].map(impact_rank).fillna(-1)

vep_sorted = vep.sort_values(['var_key', 'impact_score'], ascending=[True, False])

# first row per var_key = worst impact
vep_best = vep_sorted.groupby('var_key', as_index=False).first()

vep_dict = {
    row['var_key']: {
        'IMPACT': row['IMPACT'],
        'Consequence': row['Consequence']
    }
    for _, row in vep_best.iterrows()
}

#%%% ANNOTATE VCF

vcf_in_path  = pathToOutputVCF
vcf_out_path = pathToOutputDir +'/variants_annotated_full.vcf.gz'

vcf_in = VCF(vcf_in_path)

# Add new INFO fields to the header
vcf_in.add_info_to_header({
    'ID': 'VEP_IMPACT',
    'Description': 'VEP impact (all transcripts, collapsed)',
    'Type': 'String',
    'Number': '.'
})
vcf_in.add_info_to_header({
    'ID': 'VEP_CONSEQ',
    'Description': 'VEP consequence (all transcripts, collapsed)',
    'Type': 'String',
    'Number': '.'
})

w = Writer(vcf_out_path, vcf_in)

for var in vcf_in:
    ref = var.REF
    alt = var.ALT[0]   # if multiple ALTs, we can extend this later
    key = f"{var.CHROM}_{var.POS}_{ref}/{alt}"

    if key in vep_dict:
        ann = vep_dict[key]
        var.INFO['VEP_IMPACT'] = ann['IMPACT']
        var.INFO['VEP_CONSEQ'] = ann['Consequence']

    w.write_record(var)

w.close()
vcf_in.close()
