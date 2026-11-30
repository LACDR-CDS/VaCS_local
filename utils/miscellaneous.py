# -*- coding: utf-8 -*-
"""
Spyder Editor

This is a temporary script file.
"""

import os
import requests
import pysam
#from utils.annotationFunctions import createGTFdict
import pickle
import pandas as pd
import tqdm
import re
import subprocess


def downloadFileFromURL(url: str, destFolder: str):
    '''
    Download a file in the destination folder given the download url.

    '''
    if not os.path.exists(destFolder):
        os.makedirs(destFolder)  

    filename = url.split('/')[-1]  # be careful with file names
    filePath = os.path.join(destFolder, filename)

    r = requests.get(url, stream=True)
    if r.ok:
        print("saving to", os.path.abspath(filePath))
        with open(filePath, 'wb') as f:
            for chunk in r.iter_content(chunk_size=1024 * 8):
                if chunk:
                    f.write(chunk)
                    f.flush()
                    os.fsync(f.fileno())
    else:  # HTTP status code 4XX/5XX
        print("Download failed: status code {}\n{}".format(r.status_code, r.text))



def writeTime (pathToTime, time, message, mode = 'w'):
    with open(pathToTime, mode) as f:
        f.write(time + ' ' + message + '\n' )
        
###VCF MANIPULATION


def split_vcf(input_vcf_path, n_splits, temp_dir):
    """
    Split the VCF file into multiple smaller files.

    Parameters
    ----------
    input_vcf_path : str
        Path to the input VCF file.
    n_splits : int
        Number of smaller files to create.

    Returns
    -------
    split_files : list
        List of paths to the split VCF files.
    """
    # Create a temporary directory to store the split files
    print ("Reading vcf file...")
    vcf_in = pysam.VariantFile(input_vcf_path, "r")
    header = vcf_in.header

    # Calculate the number of records per split
    total_records = sum(1 for _ in vcf_in)
    records_per_split = total_records // (n_splits-1)
    print ('VCF file contains', total_records, 'variants.\nSplitting into', n_splits, 'files with', records_per_split, 'variants in each...')
    vcf_in.close()

    # Reopen the VCF file for splitting
    vcf_in = pysam.VariantFile(input_vcf_path, "r")
    split_files = []
    split_out = None

    for i, rec in enumerate(vcf_in):
        if i % records_per_split == 0:
            if split_out:
                split_out.close()
            split_file_path = os.path.join(temp_dir, f"split_{i // records_per_split}.vcf")
            split_files.append(split_file_path)
            split_out = pysam.VariantFile(split_file_path, "w", header=header)
        split_out.write(rec)

    if split_out:
        split_out.close()

    vcf_in.close()
    return split_files

def merge_vcf_files(input_files, output_file):
    """
    Merge multiple VCF files into a single VCF file.

    Parameters
    ----------
    input_files : list
        List of paths to the input VCF files.
    output_file : str
        Path to the output VCF file.

    Returns
    -------
    None
    """
    print ("Merging VCF files...")
    vcf_out = pysam.VariantFile(output_file, "w", header=pysam.VariantFile(input_files[0]).header)
    
    for input_file in input_files:
        vcf_in = pysam.VariantFile(input_file, "r")
        for rec in vcf_in:
            vcf_out.write(rec)
        vcf_in.close()

    vcf_out.close()
    
    
def check_umis_bulk(input_bam):
    #Returns true if UMIs
    with pysam.AlignmentFile(input_bam, "rb") as infile:
        for read in infile:
            header = read.query_name.split(':')
            if (len(header)<8):
                return False
            else:
                return True

def add_umi_tags_to_bam(input_bam, output_bam, umi_position):
    """
    Adds a UMI tag to each read in a BAM file.
    
    Parameters:
    input_bam (str): Path to the input BAM file.
    output_bam (str): Path to the output BAM file where the modified reads will be saved.
    umi_position (int): The index position in the query name where the UMI is located.
    """
    # Open the input BAM file for reading.
    with pysam.AlignmentFile(input_bam, "rb") as infile:
        # Create a new BAM file for output.
        with pysam.AlignmentFile(output_bam, "wb", template=infile) as outfile:
            # Iterate through each read in the input BAM file.
            for read in infile:
                # Split the query name to find the UMI.
                header = read.query_name.split(':')
                if len(header) > umi_position:
                    # Extract the UMI from the specified position.
                    umi = header[umi_position]
                    # Add a tag to the read. 'RX' is a commonly used tag for UMIs.
                    read.set_tag('RX', umi)
                # Write the modified read to the output BAM file.
                outfile.write(read)
                
  
