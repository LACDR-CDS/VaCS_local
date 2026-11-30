#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jan 15 15:43:55 2024

@author: rafaella
"""
import pandas as pd
from collections import defaultdict
import tqdm
import numpy as np
from multiprocessing import Pool
import os
import pysam
import subprocess
import multiprocessing
from utils.miscellaneous import split_vcf, merge_vcf_files
import shutil
from functools import partial



def annotate_vcf_parallel(inputVCFpath, gtfDict, annotDict, pathToOutputVCF, nCores=3):
    '''
    Parallelization of the annotate_vcf function, which also splits and then 
    concatenates the vcfs.
    
    Returns the path to the annotated vcf and a list of the variants that are already present in the 
    '''
    #Make a temporary folder to store the splits
    temp_dir = ('/').join(inputVCFpath.split('/')[:-1]) +'/temp'
    if not os.path.exists(temp_dir):
        os.makedirs(temp_dir)    
    
    #Split the input vcf file into th number of available threads
    split_files = split_vcf(inputVCFpath, nCores, temp_dir)

    print ("Starting annotation on", nCores, "threads.")
    # Use Manager to create a shared dictionary
    with multiprocessing.Pool(nCores) as pool:
            pathToOutputVCF
            annotate_func = partial(annotate_vcf, gtfDict=gtfDict, annotDict=annotDict)
            results = pool.map(annotate_func, split_files)
    
    #Merge back the files
    merge_vcf_files(results, pathToOutputVCF)
    #Create index file for new vcf
    command = f"tabix -p vcf {pathToOutputVCF}"
    subprocess.check_call(command, shell=True) 
    
    #Delete temp folder
    shutil.rmtree(temp_dir)
    
    return pathToOutputVCF

def annotate_vcf(pathToVCF, gtfDict, annotDict):
    '''

    Parameters
    ----------
    pathToVCF : A string specifying the path to the vcf to be annotated.
    gtfDict : A dictionary containing information from the gtf file.
    annotDict: A dicitonary with all pathogenicity annotations.
    

    Returns
    -------
    pathToNewVCF : A string specifying the path to the annotated vcf.

    '''
    
    # Read the vcf fle
    vcf_in = pysam.VariantFile(pathToVCF, "r")
    #Extract header
    header = vcf_in.header

    # Add new INFO fields to the header, which will be populated with information from the gtf file
    header.info.add("GENEINFO", number=1, type='String', description="Specifies the gene name.")
    header.info.add("LOCATION", number=1, type='String', description="Specifies if the variant is within a gene or in a non-coding region.")
    header.info.add("EXONorINTRON", number=1, type='String', description="Specifies if the variant is within the exon or intron regions of a gene.")
    header.info.add("GENEPRODUCT", number=1, type='String', description="Specifies the gene product.")
   # Add new INFO fields to the header to provide pathogenicity annotations
    header.info.add("AlphaMissense_Pathogenicity", number=1, type='String', description="AlphaMissense pathogenicity classification.")
    header.info.add("AlphaMissense_Score", number=1, type='String', description="AlphaMissense pathogenicity score.")
    header.info.add("ClinVar_Pathogenicity", number=1, type='String', description="ClinVar pathogenicity classification.")
    header.info.add("ClinVar_Phenotype", number=1, type='String', description="ClinVar phenotype information.")
    header.info.add("ClinVar_VariationIDs", number=1, type='String', description="ClinVar variation IDs.")
    header.info.add("ClinVar_variantType", number=1, type='String', description="ClinVar variant type.")
    header.info.add("Cosmic_GeneCensusTier", number=1, type='String', description="Cosmic gene census tier.")
    header.info.add("Cosmic_MutationID", number=1, type='String', description="Cosmic mutation ID.")
    header.info.add("Cosmic_Phenotype", number=1, type='String', description="Cosmic phenotype classification.")
    header.info.add("Cosmic_somaticStatus", number=1, type='String', description="Cosmic somatic status.")
    header.info.add("Cosmic_variantType", number=1, type='String', description="Cosmic variant type.")
    header.info.add("intOGen_Cancer", number=1, type='String', description="intOGen related cancer")
    header.info.add("intOGen_variantType", number=1, type='String', description="intOGen variant type.")
    

    #Set output vcf file name
    pathToOutputVCF = pathToVCF.split('.vcf.gz')[0] +'_annotated.vcf.gz'
    vcf_out = pysam.VariantFile(pathToOutputVCF , "w", header=header)
    
    #Iterate through the records
    for rec in tqdm.tqdm(vcf_in,  unit=" variants"):
        
        #Extract information about the location (inside/outside gene, in exon/intron, gene product)
        location, exon_intron, gene_product, gene_name = get_gtf_annotation_info(rec.chrom, rec.pos, gtfDict)
        rec.info['LOCATION'] = location
        if gene_product:
            rec.info['GENEPRODUCT'] = gene_product
        if location == "intragenic":
            rec.info['EXONorINTRON'] = exon_intron
        rec.info['GENEINFO'] = gene_name  # Update gene info in VCF with found or confirmed gene name
        
        #Get annotations of pathogenicity
        try:
            annotations = annotDict[rec.chrom][str(rec.pos)][rec.ref][rec.alts[0]]
        except KeyError:
            annotations = None

        if annotations is not None:
            rec = add_info_fields(rec, annotations)
        
        vcf_out.write(rec)


    vcf_out.close()
    vcf_in.close()
    
    #Create index file for new vcf
    command = f"tabix -p vcf {pathToOutputVCF}"
    subprocess.check_call(command, shell=True)
    
    return pathToOutputVCF



def get_gtf_annotation_info(chrom, pos, gtfDict, gene_name = None):
    '''
    Returns annotation information from the gtf annotation file for an input position. 

    Parameters
    ----------
    chrom : The name of the chromosome, following the same annotations as the gtfDict. 
    pos : The posiion in the chromosome.
    gtfDict : A dictionary containing information from the gtf annotation file, 
    which can be generated using the createGTFdict function.
    gene_name : The name of the gene if already known. Default: None

    Returns
    -------
    location : intragenic/intergenic annotation
    exon_intron : exon/intron annotation (or None if intergenic)
    gene_product : gene product annotation (or None if intergenic)
    gene_name : (updated) gene name (or None if intergenic)

    '''
    #Start under the assumption that position is not in a gene
    intragenic = False
    exon_found = False
    gene_product = None
          
    # Fallback to scanning entire dictionary if no gene info found or no match with gene_name
    for gene, details in gtfDict.items():
        if details.get('gene', {}).get('seqname') == chrom and details.get('gene', {}).get('start') <= pos <= details.get('gene', {}).get('end'):
            intragenic = True
            gene_product = details.get('gene', {}).get('gene_biotype')
            gene_name = gene  # Update gene name with found gene
            # Check exons in this gene
            for key, value in details.items():
                if key.startswith('exon_') and value.get('seqname') == chrom and value.get('start') <= pos <= value.get('end'):
                    exon_found = True
                    break
        if intragenic:
            break
    #Set the anootation parameters based on the information extracted from the gtf dict
    if intragenic:
        location = "intragenic"
        if exon_found:
            exon_intron = "exon"
        else:
            exon_intron = "intron"
    else:
        location = "intergenic"
        exon_intron = None
        
    return location, exon_intron, gene_product, gene_name



# Function to add INFO fields to a VCF record
def add_info_fields(rec, annotations, notAddGene = True):
    '''
    Adds the variant annotation info from variant_row to a VCF record.
    Only adds the field if it exists in the input dictionary.
    '''
    
    #If the gene needs to be added, change the INFO field name to add to GENEINFO
    if not notAddGene:
        try:
            rec['GENEINFO'] = annotations.pop('gene')
        except KeyError:
            pass
    else:
        #If it already exists and should not be added, remove the 'gene' key
        try:
            annotations.pop('gene')
        except KeyError: 
            pass
    
    # Add each field to the VCF record if it exists in the variant_row dictionary
    for field in annotations:
        try:
            rec.info[field] = annotations[field].replace ("|", " ").replace(";", ",")
        except AttributeError:
            rec.info[field] = str(annotations[field]).replace ("|", " ").replace(";", ",")

            
    return rec




def parse_gtf_line(line):
    '''
    Parse each line of the gtf file and extract information in a dictionary

    Parameters
    ----------
    line : Text line from gtf file.

    '''
    
    #Split the line 
    fields = line.strip().split('\t')
    
    # Extract attributes separately
    attributes = {item.strip().split(' ')[0] : (' ').join(item.strip().split(' ')[1:]).replace('"', '') for item in fields[8].split(';') if item}
    
    #Select the relevant information
    output = {
        'seqname': fields[0],
        'feature': fields[2],
        'start': int(fields[3]),
        'end': int(fields[4]),
    }
    
    gene_name = attributes.get("gene") or attributes.get("gene_name")\

    #Specfy exon number or gene product depending on the case
    if output['feature'] == 'exon':
        output['exon_number'] = attributes['exon_number']
    elif output['feature'] == 'gene':
        output['gene_biotype'] = attributes['gene_biotype']
        output['strand']= fields[6]

    return output, gene_name

def is_alt_contig(chrom):
    return "_" in chrom  # simple & effective for GRCh38


def createGTFdict (gtfFile):
    '''
    Converts an input gtf file into a dictionary that contains information about
    all genes and exons. 

    Parameters
    ----------
    gtfFile : The path to the gtfFile



    '''
    gtfDict = defaultdict(lambda: defaultdict(dict))
    
    with open(gtfFile, 'r') as file:
        #Read line by line
        for line in file:
            if line.startswith('#'):
                continue  # Skip comment lines
            
            #Parse the line into a dictionary
            entry, gene = parse_gtf_line(line)
            #Keep entry only if gene or exon
            if entry['feature']=='gene':
                if gene in gtfDict.keys():
                    #if alt contig replace 
                    if (is_alt_contig(gtfDict[gene]['gene']['seqname'])) & ~(is_alt_contig(entry['seqname'])):
                        gtfDict[gene]['gene'] = entry 
                elif gene not in gtfDict.keys():
                    gtfDict[gene]['gene'] = entry
            elif entry['feature'] == 'exon':
                gtfDict[gene]['exon_' + entry['exon_number']] = entry
  
    return gtfDict


def parse_gtf_attributes(attr_str):
    """
    Parse the 9th column of a GTF line into a dict.
    Example: 'gene_id "ENSG..."; gene_name "GATA4"; ...'
    """
    attrs = {}
    for field in attr_str.strip().split(";"):
        field = field.strip()
        if not field:
            continue
        if " " not in field:
            continue
        key, val = field.split(" ", 1)
        val = val.strip().strip('"')
        attrs[key] = val
    return attrs
