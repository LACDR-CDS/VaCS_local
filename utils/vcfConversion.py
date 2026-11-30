"""Convert annotated VCF files into per-allele DataFrames.

This is a cleaned-up and improved implementation of the original script.
The original implementation, vcfConversion_old.py, was used to generate
the results presented in the manuscript and is retained for reproducibility.
"""

import os
import warnings
import pandas as pd
import pysam


def _scalar(value):
    if isinstance(value, (tuple, list)):
        return ','.join('.' if v is None else str(v) for v in value)
    return value


def _allele_value(value, number, i):
    # NEW: use VCF header cardinality instead of splitting every comma-separated field.
    # Number=A: one value per ALT; Number=R: REF followed by all ALT alleles.
    if isinstance(value, (tuple, list)) and number in ('A', 'R'):
        index = i + (number == 'R')
        return value[index] if index < len(value) else None
    return _scalar(value)


def _vep_key(chrom, pos, ref, alt):
    # VEP removes shared padding bases from indels in its generated identifiers.
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return f'{chrom}_{pos}_{ref or "-"}/{alt or "-"}', alt or '-'


impact_rank = {'HIGH': 3, 'MODERATE': 2, 'LOW': 1, 'MODIFIER': 0}


def readVEPoutput(path):

    """Retain the highest-impact transcript row per uploaded variant ID and allele."""

    annotations = {}
    with open(path, encoding='utf-8') as file:
        header = None
        for line in file:
            if line.startswith('##') or not line.strip():
                continue
            if line.startswith('#Uploaded_variation'):
                header = line.rstrip('\n').lstrip('#').split('\t')
                continue
            if header is None:
                raise ValueError(f'No VEP column header in {path}')
            row = dict(zip(header, line.rstrip('\n').split('\t')))
            key = (row['Uploaded_variation'], row['Allele'])
            impact = next((field.split('=', 1)[1]
                           for field in row['Extra'].split(';')
                           if field.startswith('IMPACT=')), None)
            # Preserve the manuscript ranking; retain the consequence from
            # the same transcript row. For equal impacts, keep the first row.
            rank = impact_rank.get(impact, -1)
            if key not in annotations or rank > annotations[key][0]:
                annotations[key] = (rank, impact, row['Consequence'])
    return annotations


def convertAnnotatedVCFtoDF(vcf_file_path, annotDict, vep_file_path=None):

    info_fields = ['DP', 'AF', 'AD', 'COMMON', 'LOCATION', 'EXONorINTRON',
        'GENEPRODUCT', 'GENEINFO', 'AlphaMissense_Pathogenicity', 'AlphaMissense_Score',
        'ClinVar_Pathogenicity', 'ClinVar_Phenotype', 'ClinVar_VariationIDs', 'ClinVar_variantType',
        'Cosmic_GeneCensusTier', 'Cosmic_MutationID', 'Cosmic_Phenotype', 'Cosmic_somaticStatus',
        'Cosmic_variantType', 'intOGen_Cancer', 'intOGen_variantType', 'VEP_IMPACT', 'VEP_CONSEQ']
    
    annotation_fields = info_fields[8:]
    database_fields = annotation_fields[:-2]
    if vep_file_path is None:
        vep_file_path = os.path.join(os.path.dirname(vcf_file_path), 'vep_output.txt')
    vep = readVEPoutput(vep_file_path) if os.path.isfile(vep_file_path) else {}
    records = []
    missing_vep = 0
    with pysam.VariantFile(str(vcf_file_path)) as file:
        for rec in file:
            chrom, pos, ref = rec.chrom, rec.pos, rec.ref
            alts = rec.alts or ()
            sample = next(iter(rec.samples.values()), None)
            for i, alt in enumerate(alts):
                record_data = dict(CHROM=chrom, POS=str(pos), REF=ref, ALT=alt,
                                   FILTER=';'.join(rec.filter.keys()) or '.')
                for field in info_fields:
                    if field in rec.info:
                        value = _allele_value(rec.info[field], file.header.info[field].number, i)
                    elif sample is not None and field in sample:
                        value = _allele_value(sample[field], file.header.formats[field].number, i)
                    else:
                        value = None
                    record_data[field] = None if value is None else str(value)
                # Preserve INFO-before-FORMAT precedence from the manuscript converter.
                # AD_REF is new; only Number=R explicitly contains reference depth.
                record_data['AD_REF'] = None
                for source, header in ((rec.info, file.header.info), (sample, file.header.formats)):
                    if source is not None and 'AD' in source:
                        ad = source['AD']
                        if header['AD'].number == 'R' and isinstance(ad, tuple) and ad:
                            record_data['AD_REF'] = None if ad[0] is None else str(ad[0])
                        break
                if i != 0:
                    # Recover database annotations for the actual ALT, never ALT[0].
                    annotations = annotDict.get(chrom, {}).get(str(pos), {}).get(ref, {}).get(alt, {})
                    for field in database_fields:
                        value = annotations.get(field)
                        record_data[field] = None if value is None else str(value).replace('|', ' ').replace(';', ',')
                # NEW: recover VEP independently of the database annotations.
                # Keep existing first-ALT annotations where present for compatibility.
                keys = [(f'{chrom}_{pos}_{ref}/{alt}', alt), _vep_key(chrom, pos, ref, alt)]
                if rec.id and rec.id != '.':
                    keys.append((rec.id, _vep_key(chrom, pos, ref, alt)[1]))
                # Do not use a shared custom ID if the normalized ALT is ambiguous.
                if len(alts) > 1:
                    normalized_alt = _vep_key(chrom, pos, ref, alt)[1]
                    if sum(_vep_key(chrom, pos, ref, a)[1] == normalized_alt for a in alts) > 1 and rec.id:
                        keys = [k for k in keys if k != (rec.id, normalized_alt)]
                hits = [vep[k] for k in keys if k in vep]
                best = max(hits, key=lambda h: h[0]) if hits else None
                # Keep the original first-ALT pair if complete; otherwise
                # recover both fields together from the highest-impact row.
                if i > 0 or any(record_data[k] in (None, '.', '-')
                                for k in ('VEP_IMPACT', 'VEP_CONSEQ')):
                    if best is not None or i > 0:
                        record_data['VEP_IMPACT'] = best[1] if best else None
                        record_data['VEP_CONSEQ'] = best[2] if best else None
                if i > 0 and not hits:
                    missing_vep += 1
                records.append(record_data)
    if missing_vep:
        warnings.warn(f'{missing_vep} additional ALT alleles could not be matched to VEP output; VEP annotations left missing.')
    return pd.DataFrame(records, columns=['CHROM','POS','REF','ALT','FILTER'] + info_fields + ['AD_REF'])


columnsDF = ['CHROM', 'POS', 'REF', 'ALT', 'FILTER', 'COMMON', 'GENEINFO', 
             'LOCATION', 'EXONorINTRON', 'GENEPRODUCT', 'AlphaMissense_Pathogenicity', 
             'AlphaMissense_Score', 'ClinVar_Pathogenicity', 'ClinVar_Phenotype', 
             'ClinVar_VariationIDs','ClinVar_variantType', 'Cosmic_GeneCensusTier', 
             'Cosmic_MutationID', 'Cosmic_Phenotype', 'Cosmic_somaticStatus', 
             'Cosmic_variantType', 'intOGen_Cancer', 'intOGen_variantType',
             "VEP_IMPACT", "VEP_CONSEQ"]

def processVCFstoDFs (dataset, annotDict):
    allAnnotatedVariants = pd.DataFrame(columns = columnsDF)
    
    for folder in sorted(os.listdir(os.path.join('results', dataset))): 
        if folder in os.listdir(os.path.join ('results', dataset)):
            
            try:        
                pathToAnnotatedVCF = f'results/{dataset}/{folder}/variants_annotated_full.vcf.gz'

                annotated = convertAnnotatedVCFtoDF(pathToAnnotatedVCF, annotDict)
                annotated.loc[annotated['GENEINFO'].isin([True, 'True']), 'GENEINFO'] = None
    
                for col in ['DP', 'AF', 'AD', 'AD_REF']:
                     if col in annotated.columns:
                         annotated = annotated.rename(columns={col: col+'_'+ folder})
                
                annotated = annotated[annotated['FILTER'] == 'PASS']
                annotated[folder] = 1
                
                allAnnotatedVariants = allAnnotatedVariants.merge(annotated, how = 'outer')

            except FileNotFoundError:
                print ('Results from ' + folder + ' not found for dataset ', dataset)

    allAnnotatedVariants.to_csv(os.path.join ('results', dataset, 'allAnnotated.csv'))