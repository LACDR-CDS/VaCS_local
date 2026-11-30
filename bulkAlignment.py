#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Sep 20 11:19:40 2023

@author: rafaella
"""

import os
import utils.alignmentPreprocessing as prep, normalize_fastq_extensions
#from utils.miscellaneous import downloadFileFromURL
import sys
import subprocess


# Initialize variables
pathToFastqFiles = sys.argv[1]
projectName = sys.argv[2]
nCores = sys.argv[3]
nRAM = sys.argv[4]  


#Normalize extensions
normalize_fastq_extensions(pathToFastqFiles)

#FASTQC
if 'fastqc' not in os.listdir(os.path.join('data', projectName)):
	prep.doFastQC(pathToFastqFiles, projectName, nCores)
    
####Quality control
pathToRefAdapters = 'data/resources/adapters.fa'
pathToRefPhix = 'data/resources/phix174_ill.ref.fa.gz'

if pathToRefAdapters.split('/')[-1] not in os.listdir ('data/resources'):
    print ('Download adapter sequences from https://github.com/BioInfoTools/BBMap/blob/master/resources/adapters.fa')
if pathToRefPhix.split('/')[-1] not in os.listdir ('data/resources'):
    print ('Download phage reference genome from https://github.com/BioInfoTools/BBMap/blob/master/resources/phix174_ill.ref.fa.gz')
# Do pre-processing:
#     Adapter trimming
#     Remove phage spike in
#     Trim based on quality score
#     Remove reads shorter than 30bp

from pathlib import Path

pathToProcessed = Path('data') / projectName / 'processed'

if pathToProcessed.exists():
    r1_files = list(pathToProcessed.glob("*_1_processed.fastq.gz"))
    r2_files = list(pathToProcessed.glob("*_2_processed.fastq.gz"))

    if r1_files and r2_files:
        print("Found processed FASTQ files")
        pathToProcessed = f'data/{projectName}/processed'
    else:
       pathToProcessed = prep.bulkPreprocessing (pathToFastqFiles, projectName, 
                                          pathToRefAdapters, pathToRefPhix, 
                                          trimQuality = 30,  minLen = 30, 
                                          nRAM= nRAM)
else:
    pathToProcessed = prep.bulkPreprocessing (pathToFastqFiles, projectName, 
                                       pathToRefAdapters, pathToRefPhix, 
                                       trimQuality = 30,  minLen = 30, 
                                       nRAM= nRAM)
###Alignment
pathToGenomeReference  = 'data/resources/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna'
pathToAnnotations = 'data/resources/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf'

# https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GRCh38_major_release_seqs_for_alignment_pipelines/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz
# https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GRCh38_major_release_seqs_for_alignment_pipelines/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf.gz 

overhang = 50
pathToGenomeDir = 'data/resources/genomeIndices'
if pathToGenomeDir.split('/')[-1] not in os.listdir ('data/resources'):
    prep.createGenomeIndices (pathToGenomeReference, pathToAnnotations, pathToGenomeDir, overhang)

#Run alignment
pathToAlignment = prep.runSTARaligner (pathToProcessed, pathToGenomeDir, nCores)

#Align and sort file
AlignmentFile =  os.path.join(pathToAlignment, [file for file in  os.listdir(pathToAlignment) if file.endswith('Aligned.out.bam')][0])
SortedFile = os.path.join(pathToAlignment, 'Aligned_sorted_withdecoy.out.bam')

command = f'samtools sort {AlignmentFile} -o {SortedFile}'
subprocess.check_call(command, shell=True)
print ('Finished sorting.')
command = f'samtools index {SortedFile}'
subprocess.check_call(command, shell=True)

#Remove reads aligned to decoy
command = f"samtools view -b -o {os.path.join(pathToAlignment, 'excluded_decoy_reads.bam')} \
                                {os.path.join(pathToAlignment,'Aligned_sorted_withdecoy.out.bam')} \
                            -U {os.path.join(pathToAlignment,'Aligned_sorted.out.bam')} \
                            -L data/resources/decoys.bed &&\
            samtools index {os.path.join(pathToAlignment,'Aligned_sorted.out.bam')}"
subprocess.check_call(command, shell=True)

command = f"rm {os.path.join(pathToAlignment,'Aligned_sorted_withdecoy.out.bam*')}"
subprocess.check_call(command, shell=True)

#Remove processed temp folder
command = f'rm -r {pathToProcessed}'
subprocess.check_call(command, shell=True)


#Extract count matrix after alignment
countMatrix = prep.extractCountMatrixBulk (pathToAlignment)




