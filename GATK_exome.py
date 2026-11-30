#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov  8 15:57:00 2023

@author: rafaella
"""

import os
import subprocess
from utils.miscellaneous import writeTime, check_umis_bulk
import time
import sys


pathToBam = sys.argv[1]
projectName = sys.argv[2]
nRAM = sys.argv[3]

### Path to output directorIES
pathToOutputDir = os.path.join ('results', projectName, 'GATK')
if not os.path.exists(pathToOutputDir):
    os.makedirs(pathToOutputDir)

### Path to temporary directory in which to store the files during processing
pathToTemp= os.path.join (pathToOutputDir,'temp')
if not os.path.exists(pathToTemp):
    os.makedirs(pathToTemp)

#Path to reference genome 
#https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/reference/GCF_000001405.40_GRCh38.p14/ 
pathToReference = 'data/resources/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna'
#Read vcf of known indels
## No longer use dbSNP : https://gatk.broadinstitute.org/hc/en-us/articles/360035890811-Resource-bundle
pathToKnownIndels1 = 'data/resources/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz'
pathToKnownIndels2 = 'data/resources/resources_broad_hg38_v0_1000G_phase1.snps.high_confidence.hg38.vcf.gz'
pathToKnownIndels3 = 'data/resources/resources_broad_hg38_v0_Homo_sapiens_assembly38.known_indels.vcf.gz'

pathToTimer = os.path.join (pathToOutputDir, 'time.txt')

#%%
writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Start GATK' )

#Create fasta index file
if pathToReference.split('/')[-1] + ".fai" not in os.listdir ('/'.join(pathToReference.split('/')[:-1])):
    command = "samtools faidx {} -o {}".format(pathToReference, pathToReference + '.fai')
    subprocess.check_call(command, shell=True)

# #Create reference dict file
if pathToReference.split('/')[-1].split('.fna')[0]+'.dict' not in os.listdir(('/').join(pathToReference.split('/')[:-1])):
    command = "java -jar $PICARD CreateSequenceDictionary -R {} -O {}".format(pathToReference,
                                                                      pathToReference.split('.f')[0]+'.dict')
    subprocess.check_call(command, shell=True)


writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Start marking duplicates' , 'a')

###     Mark duplicates by UMI
print ('Starting umi deduplication...')
##Create umi-dedup command

#set umi recognition from read name if data is bulk
if (check_umis_bulk(pathToBam)):
    command = f"umi_tools dedup --stdin {pathToBam}\
                                --log={os.path.join (pathToTemp, 'umi_tools_log.log')}\
                                --umi-separator=':'\
                                 > {(os.path.join (pathToTemp, 'marked_duplicates.bam'))}"
#if no UMIs, then do mark duplicates based on sequence
else: 
    command ="gatk MarkDuplicates \
                  -I {} \
                  -O {} \
                  -M {}".format (pathToBam, 
                                  os.path.join (pathToTemp, "marked_duplicates.bam"),
                                  os.path.join (pathToTemp, "marked_dup_metrics.txt"))

subprocess.check_call(command, shell=True)
       
writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Finished Marked Duplicates' , 'a')

pathToBam = os.path.join (pathToTemp, "marked_duplicates.bam")

#%%

#Fix read groups if needed
writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Checking for read groups and adding them if necessary...' , 'a')

command = """
if samtools view -H {pathToBam} | grep -q "^@RG"; then
    echo "The BAM file already contains @RG tags."
else
    echo "The BAM file does not contain @RG tags. Adding @RG tags..."
    java -jar "$PICARD" AddOrReplaceReadGroups \\
        -I {pathToBam} \\
        -O {outputPath}/marked_duplicates_RG.bam \\
        --SORT_ORDER coordinate \\
        --RGID 1 \\
        --RGLB lib1 \\
        --RGPU unit1 \\
        --RGPL ILLUMINA \\
        --RGSM {projectName}\\
        --CREATE_INDEX True; \\
    echo "Added @RG tags to the BAM file."
fi
""".format(pathToBam=pathToBam, outputPath=pathToTemp, projectName=projectName)
                    
subprocess.check_call(command, shell=True)

# Check if a new file with added read groups was made, and update variable
if os.path.exists(os.path.join (pathToTemp, "marked_duplicates_RG.bam")):
    pathToBam =  os.path.join (pathToTemp, "marked_duplicates_RG.bam") 

#%%
###    Recalibrate quality scores

writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Start BaseRecalibrator' , 'a')

#Run the base recalibrator
command = 'gatk BaseRecalibrator \
          -I {} \
          -R {} \
          --known-sites {} \
          --known-sites {} \
          --known-sites {} \
          --use-original-qualities \
          -O {}'.format (pathToBam,
                   pathToReference,
                   pathToKnownIndels1,
                   pathToKnownIndels2,
                   pathToKnownIndels3,
                   os.path.join (pathToTemp, "recalibrated.table"))
subprocess.call(command, shell=True)

writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Finished BaseRecalibrator' , 'a')
writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Start ApplyBQSR' , 'a')

#Apply the recalibrator on the base scores
command = 'gatk ApplyBQSR\
           -I {} \
           -bqsr {} \
           -O {}'.format ( pathToBam,
           os.path.join (pathToTemp, "recalibrated.table"),
           os.path.join (pathToOutputDir, "recalibrated.bam"))
subprocess.call(command, shell=True)

pathToBamforVC = os.path.join (pathToOutputDir, "recalibrated.bam")


writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Finished ApplyBQSR' , 'a')


#%%

writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Start HaploTypeCaller' , 'a')


###     Haplotype caller
command = 'gatk --java-options "-Xms{}g" \
           HaplotypeCaller \
           -R {} \
           -I {}\
           -O {}\
           -ERC GVCF \
           -G StandardAnnotation \
           -G AS_StandardAnnotation \
           -new-qual \
           -GQB 10 -GQB 20 -GQB 30 -GQB 40 -GQB 50 -GQB 60 -GQB 70 -GQB 80 -GQB 90'.format(nRAM, pathToReference, pathToBamforVC,
                             os.path.join (pathToTemp, "variants_gvcf.vcf.gz"))
    
command = command + ' -bamout {}'.format(os.path.join (pathToOutputDir, "HCbamout.bam")) 
subprocess.check_call(command, shell=True)


command =  'gatk --java-options "-Xms{}g" GenotypeGVCFs \
   -R {}  \
   -V {} \
   -O {}'.format(nRAM, pathToReference, os.path.join (pathToTemp, "variants_gvcf.vcf.gz"), os.path.join (pathToTemp, "variants.vcf.gz"))
subprocess.check_call(command, shell=True)

writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Finished HaploTypeCaller' , 'a')

writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Start VariantFiltration' , 'a')

command = 'gatk VariantFiltration\
            --R {} \
			--V {} \
			--filter-name "FS" \
			--filter "FS > 30.0" \
			--filter-name "QD" \
			--filter "QD < 2.0" \
            --filter-name "MQ" \
 			--filter "MQ < 40.0" \
            --filter-name "MQRankSum" \
 			--filter "MQRankSum < -3.0" \
            --filter-name "ReadPosRankSum" \
			--filter "ReadPosRankSum < -3.0" \
             --filter-name "SOR" \
 			--filter "SOR > 3.0" \
			-O {}'.format (pathToReference,
                           os.path.join (pathToTemp, "variants.vcf.gz"),
                           os.path.join (pathToOutputDir, "variants.vcf.gz"))
subprocess.check_call(command, shell=True)

         
writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Finished VariantFiltration' , 'a')
  

#Delete temporary folder
subprocess.check_call( f'rm -r {pathToTemp}', shell = True)

writeTime (pathToTimer, time.strftime("%D %H:%M:%S", time.localtime()), 'Finished pipeline' , 'a')
