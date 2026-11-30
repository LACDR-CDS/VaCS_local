#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jul 29 14:02:05 2024

@author: rafaella
"""

import subprocess
import os
import glob
import sys
import utils.alignmentPreprocessing as prep


# Initialize variables
pathToFastqFiles = sys.argv[1]
projectName = sys.argv[2]
nCores = sys.argv[3] 
nRAM = sys.argv[4]

# FASTQC
if 'fastqc' not in os.listdir(os.path.join('data', projectName)):
    prep.doFastQC(pathToFastqFiles, projectName, nCores)

#Create output directory
pathToOutputDir = os.path.join ('data', projectName, 'bwa')
if not os.path.exists(pathToOutputDir):
    os.makedirs(pathToOutputDir)
 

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
#     Remove reads shorter than 36bp
pathToProcessed = prep.bulkPreprocessing (pathToFastqFiles, projectName, 
                                          pathToRefAdapters, pathToRefPhix, 
                                          trimQuality = 30,  minLen = 36, 
                                          nRAM= nRAM)

#Index genome if needed
pathToRefGenome = 'data/resources/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna'
if pathToRefGenome.split('/')[-1] + '.bwt' not in os.listdir('/'.join(pathToRefGenome.split('/')[:-1])):
    subprocess.check_call(f'bwa index {pathToRefGenome}', shell=True)


#Get R1 and R2 files
R1files = glob.glob(os.path.join(pathToProcessed, '*1_processed.fastq.gz'))
R2files = glob.glob(os.path.join(pathToProcessed, '*2_processed.fastq.gz'))

#Ensure order
R1files.sort()
R2files.sort()

#Align with bwa


if len(R1files)>1:
    command = f"""bash -lc "bwa mem -M  -t {nCores} {pathToRefGenome} <(cat {' '.join(R1files)}) <(cat {' '.join(R2files)}) | samtools sort -o {os.path.join(pathToOutputDir, 'Aligned_sorted_withdecoy.bam')} &&\
                samtools index {os.path.join(pathToOutputDir,'Aligned_sorted_withdecoy.bam')}"
                """
else:
    command = f"bwa mem -t {nCores} {pathToRefGenome} {R1files[0]} {R2files[0]} | samtools sort -o {os.path.join(pathToOutputDir, 'Aligned_sorted_withdecoy.bam')} &&\
                samtools index {os.path.join(pathToOutputDir,'Aligned_sorted_withdecoy.bam')}"
subprocess.check_call(command, shell=True)


#Remove reads aligned to decoy
command = f"samtools view -b -o {os.path.join(pathToOutputDir, 'excluded_decoy_reads.bam')} \
                                {os.path.join(pathToOutputDir,'Aligned_sorted_withdecoy.bam')} \
                            -U {os.path.join(pathToOutputDir,'Aligned_sorted.bam')} \
                            -L data/resources/decoys.bed &&\
            samtools index {os.path.join(pathToOutputDir,'Aligned_sorted.bam')}"
subprocess.check_call(command, shell=True)


#Remove reads aligned to decoy
command = f"samtools view -b -o {os.path.join(pathToOutputDir, 'excluded_decoy_reads.bam')} \
                                {os.path.join(pathToOutputDir,'Aligned_sorted_withdecoy.bam')} \
                            -U {os.path.join(pathToOutputDir,'Aligned_sorted.bam')} \
                            -L data/resources/decoys.bed &&\
            samtools index {os.path.join(pathToOutputDir,'Aligned_sorted.bam')}"
subprocess.check_call(command, shell=True)

command = f"rm {os.path.join(pathToOutputDir,'Aligned_sorted_withdecoy.bam*')}"
subprocess.check_call(command, shell=True)

#Remove processed temp folder
command = f'rm -r {pathToProcessed}'
subprocess.check_call(command, shell=True)
