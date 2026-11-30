"""Small-score VaCS: weights and formula retained from riskScore.py."""
import pandas as pd
import math
import json
import os
DEFAULT_WEIGHTS = {'AlphaMissense': {'Multiplier': 1}, 'ClinVar': {'Pathogenic': 1, 'Likely pathogenic': 0.9, 'VUS / uncertain / conflicting': 0.5, 'Benign / likely benign': 0}, 'COSMIC': {'Confirmed somatic': 1, 'Reported somatic': 0.5, 'Unknown origin': 0.25}, 'intOGen': {'Driver': 1, 'Passenger': 0.5}, 'Location': {'Exonic': 1, 'Intronic': 0.5, 'Other': 0}, 'Cancer Gene Census': {'Tier 1': 2, 'Tier 2': 1.5, 'Other genes': 1}, 'VEP': {'loss of function': 2, 'missense': 1.5, 'synonymous': 0.1, 'UTR': 0.5, 'splice region/intronic': 0.7, 'noncoding/regulatory region': 0.3, 'unknown': 1}}
WEIGHT_WARNING = 'The VaCS scoring module has only been tested using the default annotation weights. Results obtained using custom weights should be interpreted with caution; variant prioritization and gene-level scores may change.'

def max_score(w):
    return (w['AlphaMissense']['Multiplier'] + sum(max(w[g].values()) for g in ('ClinVar','COSMIC','intOGen')) + max(w['Location'].values()) * max(w['Cancer Gene Census'].values())) * max(w['VEP'].values())

def validate_weights(raw=None):
    if raw is None:
        raw = DEFAULT_WEIGHTS
    if not isinstance(raw, dict) or raw.keys() != DEFAULT_WEIGHTS.keys():
        raise ValueError('Invalid weight groups')
    result = {}
    for group, defaults in DEFAULT_WEIGHTS.items():
        values = raw[group]
        if not isinstance(values, dict) or values.keys() != defaults.keys():
            raise ValueError('Invalid weights for ' + group)
        result[group] = {}
        for label, value in values.items():
            if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 2:
                raise ValueError('Weights must be finite numbers between 0 and 2')
            result[group][label] = float(value)
    if max_score(result) <= 0:
        raise ValueError('Maximum possible score must be greater than zero')
    return result

def weights_from_env():
    return validate_weights(json.loads(os.environ.get('VACS_WEIGHTS', 'null')))


BUCKET_ORDER = ['loss of function','missense','synonymous','UTR','splice region/intronic','noncoding/regulatory region','unknown']
TERMS = {
'stop_gained':'loss of function','stop_lost':'loss of function','start_lost':'loss of function','splice_acceptor_variant':'loss of function','splice_donor_variant':'loss of function',
'missense_variant':'missense','missense_variant,splice_region_variant':'missense','synonymous_variant':'synonymous','stop_retained_variant':'synonymous',
'5_prime_UTR_variant':'UTR','3_prime_UTR_variant':'UTR','splice_region_variant':'splice region/intronic','splice_polypyrimidine_tract_variant':'splice region/intronic','splice_donor_region_variant':'splice region/intronic','intron_variant':'splice region/intronic',
'non_coding_transcript_exon_variant':'noncoding/regulatory region','non_coding_transcript_variant':'noncoding/regulatory region','regulatory_region_variant':'noncoding/regulatory region','upstream_gene_variant':'noncoding/regulatory region','downstream_gene_variant':'noncoding/regulatory region'}
WEIGHTS = {'loss of function':2.0,'missense':1.5,'synonymous':0.1,'UTR':0.5,'splice region/intronic':0.7,'noncoding/regulatory region':0.3,'unknown':1.0}

def score_pathogenicity(row, w=DEFAULT_WEIGHTS):
    scores=[]
    am=pd.to_numeric(row.get('AlphaMissense_Score'), errors='coerce')
    if pd.notna(am): scores.append(float(am)*w['AlphaMissense']['Multiplier'])
    clin=str(row.get('ClinVar_Pathogenicity','')).lower()
    if 'pathogenic' in clin and 'likely' not in clin: scores.append(w['ClinVar']['Pathogenic'])
    elif 'likely pathogenic' in clin: scores.append(w['ClinVar']['Likely pathogenic'])
    elif 'vus' in clin or 'uncertain' in clin or 'conflicting' in clin: scores.append(w['ClinVar']['VUS / uncertain / conflicting'])
    elif 'benign' in clin: scores.append(w['ClinVar']['Benign / likely benign'])
    cosmic=row.get('Cosmic_somaticStatus')
    if cosmic=='Confirmed somatic variant': scores.append(w['COSMIC']['Confirmed somatic'])
    elif cosmic=='Reported in another cancer sample as somatic': scores.append(w['COSMIC']['Reported somatic'])
    elif cosmic=='Variant of unknown origin': scores.append(w['COSMIC']['Unknown origin'])
    intogen=str(row.get('intOGen_Cancer','')).split(':')[0]
    if intogen=='Driver': scores.append(w['intOGen']['Driver'])
    elif intogen=='Passenger': scores.append(w['intOGen']['Passenger'])
    return sum(scores)

def score_location(row, w=DEFAULT_WEIGHTS):
    if row.get('LOCATION')=='intragenic':
        if row.get('EXONorINTRON')=='exon': return w['Location']['Exonic']
        if row.get('EXONorINTRON')=='intron': return w['Location']['Intronic']
    return w['Location']['Other']

def score_consequence(value, w=DEFAULT_WEIGHTS):
    terms=set(str(value).split(','))
    buckets={TERMS[t.strip()] for t in terms if t.strip() in TERMS}
    bucket=next((b for b in BUCKET_ORDER if b in buckets),'unknown')
    return bucket, w['VEP'][bucket]

def score_small(df,census,weights=None):
    w=validate_weights(weights)
    df=df.copy()
    tiers=dict(zip(census.GENE_SYMBOL.astype(str),pd.to_numeric(census.TIER,errors='coerce')))
    df['score_pathogenicity']=df.apply(score_pathogenicity,axis=1,w=w)
    df['score_location']=df.apply(score_location,axis=1,w=w)
    def gene_weight(g):
        t=tiers.get(str(g))
        return w['Cancer Gene Census']['Tier 1' if t==1 else 'Tier 2' if t==2 else 'Other genes']
    df['gene_score']=df['GENEINFO_resolved'].map(gene_weight)
    consequences=df.get('VEP_CONSEQ',pd.Series(index=df.index,dtype=object)).map(lambda value: score_consequence(value,w))
    df['consequence_bucket']=[v[0] for v in consequences]
    df['vep_score']=[v[1] for v in consequences]
    df['final_score']=(df['score_pathogenicity']+df['score_location']*df['gene_score'])*df['vep_score']
    df['normalized_final_score']=df['final_score']/max_score(w)
    return df