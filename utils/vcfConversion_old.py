#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 11 15:34:51 2024

@author: rafaella
"""


import pandas as pd
import os
from matplotlib_venn import venn3, venn2
import numpy as np
import gzip
import tqdm
import subprocess
import pickle
from collections import defaultdict
from multiprocessing import Pool


def convertAnnotatedVCFtoDF (vcf_file_path, annotDict):
# List of INFO fields to extract
    info_fields = ["DP", "AF", "AD", "COMMON", 
        "LOCATION", "EXONorINTRON", "GENEPRODUCT", "GENEINFO",
        "AlphaMissense_Pathogenicity", "AlphaMissense_Score",
        "ClinVar_Pathogenicity", "ClinVar_Phenotype", "ClinVar_VariationIDs", "ClinVar_variantType",
        "Cosmic_GeneCensusTier", "Cosmic_MutationID", "Cosmic_Phenotype", "Cosmic_somaticStatus", "Cosmic_variantType",
        "intOGen_Cancer", "intOGen_variantType", "VEP_IMPACT", "VEP_CONSEQ"
    ]
    
    annotation_fields = [
        "AlphaMissense_Pathogenicity", "AlphaMissense_Score",
        "ClinVar_Pathogenicity", "ClinVar_Phenotype", "ClinVar_VariationIDs", "ClinVar_variantType",
        "Cosmic_GeneCensusTier", "Cosmic_MutationID", "Cosmic_Phenotype", "Cosmic_somaticStatus", 
        "Cosmic_variantType", "intOGen_Cancer", "intOGen_variantType", "VEP_IMPACT", "VEP_CONSEQ"
    ]
    
    # Initialize a list to store each record's data as a dictionary
    records = []
    
    # Open and read the VCF file
    with gzip.open(vcf_file_path, 'rt', encoding='utf-8') as file:
        for line in file:
            # Skip header lines
            if line.startswith('#'):
                continue
            
            # Split the line into columns
            columns = line.strip().split('\t')
            chrom, pos, vid, ref, alt, qual, filt, info = columns[:8]
            alts = alt.strip().split(',')
               
            # Parse the INFO field
            info_dict = {}
            for entry in info.split(';'):
                if '=' in entry:
                    key, value = entry.split('=', 1)
                    info_dict[key] = value
                else:
                    info_dict[entry] = None
            
            # Parse the FORMAT field
            format_dict = {}
            if len(columns)>8 :
                format_keys = columns[8].split(':')
                format_vals =  columns[9].split(':')
                for i in range(len(format_keys)):
                    format_dict[format_keys[i]] = format_vals[i]        
            
            for i in range(len(alts)):
                alt = alts[i]
                # Create a record dictionary
                record_data = {
                    'CHROM': chrom,
                    'POS': pos,
                    'REF': ref,
                    'ALT': alt,
                    'FILTER': filt
                    }
                
               #If it's not the first alt allele, then we have to find again the annotation
                if i!= 0:                    
                    for key in annotation_fields:
                        info_dict[key] = None
                    try:
                        #If the annotation exists
                        annotations = annotDict[chrom][str(pos)][ref][alt]
                        # Add the new annotations to the info_dict
                        for annot in annotations.keys():
                            info_dict[annot] = str(annotations[annot]).replace ("|", " ").replace(";", ",")
                    except KeyError:
                        #Annotation does not exist
                        for annot in annotation_fields:
                            info_dict[annot] = None
                            
                # Add the specified INFO fields
                for field in info_fields:
                    #Info fields which have values 
                    if (field not in annotation_fields):
                        if field in info_dict.keys():
                            entries = str(info_dict.get(field, None)).strip().split(',')
                            if len(entries) == 1:
                                record_data[field] = entries[0]
                            else:
                                record_data[field] = entries[i]
                        elif field in format_dict.keys():
                            entries = str(format_dict.get(field, None)).strip().split(',')
                            if len(entries) == 1:
                                record_data[field] = entries[0]
                            elif field == 'AD':
                                 #In GATK, AD is in FORMAT, and follows the pattern: REF,ALT1,ALT2
                                 record_data[field] = format_dict.get(field, None).strip().split(',')[i+1]
                            else:
                                 record_data[field] = format_dict.get(field, None).strip().split(',')[i]
                            
                    else:
                        if field in info_dict.keys():
                            record_data[field] = info_dict.get(field, None)

                # Append the record data to the list
                records.append(record_data)
            
        # Convert the list of records to a pandas DataFrame
        df = pd.DataFrame(records)
            
        return df


columnsDF = ['CHROM', 'POS', 'REF', 'ALT', 'FILTER', 'COMMON', 'GENEINFO', 
             'LOCATION', 'EXONorINTRON', 'GENEPRODUCT', 'AlphaMissense_Pathogenicity', 
             'AlphaMissense_Score', 'ClinVar_Pathogenicity', 'ClinVar_Phenotype', 
             'ClinVar_VariationIDs','ClinVar_variantType', 'Cosmic_GeneCensusTier', 
             'Cosmic_MutationID', 'Cosmic_Phenotype', 'Cosmic_somaticStatus', 
             'Cosmic_variantType', 'intOGen_Cancer', 'intOGen_variantType',
             "VEP_IMPACT", "VEP_CONSEQ"]

def processVCFstoDFs (dataset, annotDict):
    allAnnotatedVariants = pd.DataFrame(columns = columnsDF)
    
    for folder in ['GATK', 'monopogen', 'cellsnp', 'simulated']:
        if folder in os.listdir(os.path.join ('results', dataset)):
            
            try:        
                pathToAnnotatedVCF = f'results/{dataset}/{folder}/variants_annotated_full.vcf.gz'

                annotated = convertAnnotatedVCFtoDF(pathToAnnotatedVCF, annotDict)
                annotated.loc[annotated['GENEINFO'] == True, 'GENEINFO'] = None
    
                for col in ['DP', 'AF', 'AD']:
                     if col in annotated.columns:
                         annotated = annotated.rename(columns={col: col+'_'+ folder})
                
                annotated = annotated[annotated['FILTER'] == 'PASS']
                annotated[folder] = 1
                
                allAnnotatedVariants = allAnnotatedVariants.merge(annotated, how = 'outer')

            except FileNotFoundError:
                print ('Results from ' + folder + ' not found for dataset ', dataset)

        allAnnotatedVariants.to_csv(os.path.join ('results', dataset, 'allAnnotated.csv'))
       
