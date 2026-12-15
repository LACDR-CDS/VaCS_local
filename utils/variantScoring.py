"""Small-score VaCS: weights and formula retained from riskScore.py."""
import pandas as pd
import math
import json
import os
from tqdm.auto import tqdm

tqdm.pandas()

pathToCosmicGeneCensus = 'data/resources/Cosmic_CancerGeneCensus_v99_GRCh38.tsv.gz'
CosmicGenes = pd.read_csv(pathToCosmicGeneCensus, compression = 'gzip', sep = '\t')

def score_pathogenicity(row):
    scores = []
    # AlphaMissense
    am = row.get("AlphaMissense_Score", float("nan"))
    if not pd.isna(am):
        scores.append(float(am))

    # ClinVar
    clin = str(row.get("ClinVar_Pathogenicity", "")).lower()
    if "pathogenic" in clin and "likely" not in clin:
        scores.append(1.0)
    elif "likely pathogenic" in clin:
        scores.append(0.9)
    elif "vus" in clin or "uncertain" in clin or "conflicting" in clin:
        scores.append(0.5)
    elif "benign" in clin:
        scores.append(0)

    # COSMIC variant evidence
    cosmic_id = row.get("Cosmic_somaticStatus", float("nan"))
    if cosmic_id == "Confirmed somatic variant":
        scores.append(1.0)
    elif cosmic_id == 'Reported in another cancer sample as somatic':
        scores.append(0.5)
    elif cosmic_id == 'Variant of unknown origin':
        scores.append(0.25)

    #intOGen
    intogen = row.get('intOGen_Cancer', str("nan"))
    if str(intogen).split(':')[0] == 'Driver':
        scores.append(1)
    elif str(intogen).split(':')[0] == 'Passenger':
        scores.append(0.5)

    #intOGen
    if not scores:
        return 0

    return sum(scores)


def score_location(row):
    if row.get("LOCATION") == 'intragenic':
        if row.get("EXONorINTRON") == 'exon':
            return 1
        elif row.get("EXONorINTRON") == 'intron':
            return 0.5
    elif row.get("LOCATION") == 'intergenic':
        return 0


def score_gene(row, CosmicGenes):
    gene = row.get("GENEINFO")
    if gene not in CosmicGenes.GENE_SYMBOL.unique():
       return 1
    elif CosmicGenes[CosmicGenes.GENE_SYMBOL == gene].TIER.values[0] == 1:
       return 2
    elif CosmicGenes[CosmicGenes.GENE_SYMBOL == gene].TIER.values[0] == 2:
       return 1.5
    

#Classify VEP TERMS
# severity order: earlier = more severe
bucket_order = [
    "loss of function",
    "missense",
    "synonymous",
    "UTR",
    "splice region/intronic",
    "noncoding/regulatory region",
    "unknown",
]

term_to_bucket = {
    # 1) High-impact coding / LoF
    "stop_gained": "loss of function",
    "stop_lost": "loss of function",
    "start_lost": "loss of function",
    "splice_acceptor_variant": "loss of function",
    "splice_donor_variant": "loss of function",

    # 2) Missense # aa change, needs more context such as AlphaMissense to estimate impact 
    "missense_variant": "missense",
    "missense_variant,splice_region_variant": "missense",  

    # 3) Synonymous / other coding #no change in aa; maybe affects splicing or mRNA stability 
    "synonymous_variant": "synonymous",
    "stop_retained_variant": "synonymous",

    # 4) UTR
    "5_prime_UTR_variant": "UTR",
    "3_prime_UTR_variant": "UTR",

    # 5) Splice region / intronic
    "splice_region_variant": "splice region/intronic",
    "splice_polypyrimidine_tract_variant": "splice region/intronic",
    "splice_donor_region_variant": "splice region/intronic",
    "intron_variant": "splice region/intronic",

    # 6) Noncoding & regulatory ## hard to interpret due to outside protein coding
    "non_coding_transcript_exon_variant": "noncoding/regulatory region",
    "non_coding_transcript_variant": "noncoding/regulatory region",
    "regulatory_region_variant": "noncoding/regulatory region",
    "upstream_gene_variant": "noncoding/regulatory region",
    "downstream_gene_variant": "noncoding/regulatory region",
}

bucket_to_score = {
    "loss of function": 2.0,
    "missense": 1.5,
    "synonymous": 0.1,
    "UTR": 0.5,
    "splice region/intronic": 0.7,
    "noncoding/regulatory region": 0.3,
    "unknown": 1.0,
}

# generic function to map a (possibly comma-separated) consequence string
def classify_consequence(cons_str: str) -> str:

    if pd.isna(cons_str) or cons_str == "-" or cons_str == "":
        return "unknown"

    terms = [t.strip() for t in cons_str.split(",") if t.strip()]

    buckets = set()
    for t in terms:
        b = term_to_bucket.get(t)
        if b is not None:
            buckets.add(b)

    if not buckets:
        return "unknown"

    # return the most severe bucket according to bucket_order
    for b in bucket_order:
        if b in buckets:
            return b

    return "unknown"



def vep_score (row):
    bucket = classify_consequence(row.VEP_CONSEQ)
    return float(bucket_to_score.get(bucket, 0.0))


#Classify them

# severity order: earlier = more severe
bucket_order = [
    "loss of function",
    "missense",
    "synonymous",
    "UTR",
    "splice region/intronic",
    "noncoding/regulatory region",
    "unknown",
]

term_to_bucket = {
    # 1) High-impact coding / LoF
    "stop_gained": "loss of function",
    "stop_lost": "loss of function",
    "start_lost": "loss of function",
    "splice_acceptor_variant": "loss of function",
    "splice_donor_variant": "loss of function",

    # 2) Missense # aa change, needs more context such as AlphaMissense to estimate impact 
    "missense_variant": "missense",
    "missense_variant,splice_region_variant": "missense",  

    # 3) Synonymous / other coding #no change in aa; maybe affects splicing or mRNA stability 
    "synonymous_variant": "synonymous",
    "stop_retained_variant": "synonymous",

    # 4) UTR
    "5_prime_UTR_variant": "UTR",
    "3_prime_UTR_variant": "UTR",

    # 5) Splice region / intronic
    "splice_region_variant": "splice region/intronic",
    "splice_polypyrimidine_tract_variant": "splice region/intronic",
    "splice_donor_region_variant": "splice region/intronic",
    "intron_variant": "splice region/intronic",

    # 6) Noncoding & regulatory ## hard to interpret due to outside protein coding
    "non_coding_transcript_exon_variant": "noncoding/regulatory region",
    "non_coding_transcript_variant": "noncoding/regulatory region",
    "regulatory_region_variant": "noncoding/regulatory region",
    "upstream_gene_variant": "noncoding/regulatory region",
    "downstream_gene_variant": "noncoding/regulatory region",
}

bucket_to_score = {
    "loss of function": 2.0,
    "missense": 1.5,
    "synonymous": 0.1,
    "UTR": 0.5,
    "splice region/intronic": 0.7,
    "noncoding/regulatory region": 0.3,
    "unknown": 1.0,
}

# generic function to map a (possibly comma-separated) consequence string
def classify_consequence(cons_str: str) -> str:

    if pd.isna(cons_str) or cons_str == "-" or cons_str == "":
        return "unknown"

    terms = [t.strip() for t in cons_str.split(",") if t.strip()]

    buckets = set()
    for t in terms:
        b = term_to_bucket.get(t)
        if b is not None:
            buckets.add(b)

    if not buckets:
        return "unknown"

    # return the most severe bucket according to bucket_order
    for b in bucket_order:
        if b in buckets:
            return b

    return "unknown"



def vep_score (row):
    bucket = classify_consequence(row.VEP_CONSEQ)
    return float(bucket_to_score.get(bucket, 0.0))

def score_small(variants):
    
    variants["score_pathogenicity"] = variants.progress_apply(score_pathogenicity, axis=1)
    variants["score_location"] = variants.progress_apply(score_location, axis=1)
    variants["gene_score"] = variants.progress_apply(lambda row: score_gene(row, CosmicGenes),axis=1)
    variants["vep_score"] = variants.progress_apply(vep_score,axis=1)
    
    #Final score
    variants["final_score"] = (
            (
            variants["score_pathogenicity"]
            + variants["score_location"] * variants["gene_score"]
            )
            * variants["vep_score"] 
    )
    
    #SCORE IS BETWEEN 0 AND 800 max
    MAX_RISK = 12      #(max 4 pathog + max 2 location) * max 2 vep
    #Normalize
    variants["normalized_final_score"] = variants["final_score"] / (MAX_RISK)
    
    return variants

