"""Conservative resolution of read-through gene symbols using GTF intervals."""
import pandas as pd


def resolve_genes(df, gtf, census):
    tier = dict(zip(census.GENE_SYMBOL.astype(str), pd.to_numeric(census.TIER, errors='coerce')))
    def resolve(row):
        original = row.get('GENEINFO')
        if pd.isna(original) or not isinstance(original, str) or '-' not in original:
            return original, 'unchanged'
        # Only resolve when both components are annotated genes and at least one overlaps.
        parts = original.split('-')
        if len(parts) != 2 or any(p not in gtf or 'gene' not in gtf[p] for p in parts):
            return original, 'unchanged'
        matches = []
        for part in parts:
            g = gtf[part]['gene']
            if str(g['seqname']) == str(row['CHROM']) and int(g['start']) <= int(row['POS']) <= int(g['end']):
                matches.append(part)
        if not matches:
            return original, 'no_overlap'
        # An unambiguous overlap is safe; if two genes overlap, prefer cancer census tier.
        if len(matches) == 1:
            return matches[0], 'unique_genomic_overlap'
        ranked = sorted(matches, key=lambda x: (0 if tier.get(x) == 1 else 1 if tier.get(x) == 2 else 2, parts.index(x)))
        if (tier.get(ranked[0]) == 1 and tier.get(ranked[1]) != 1) or (tier.get(ranked[0]) == 2 and tier.get(ranked[1]) not in (1,2)):
            return ranked[0], 'cosmic_tier_preference'
        return original, 'ambiguous_overlap'
    resolved = df.apply(resolve, axis=1)
    df = df.copy()
    df['GENEINFO_resolved'] = [r[0] for r in resolved]
    df['GENEINFO_resolution'] = [r[1] for r in resolved]
    return df
