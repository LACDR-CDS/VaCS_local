#!/usr/bin/env python3
"""Count paired-end RNA-seq fragments over RefSeq gene bodies."""
import argparse
import csv
import re
import subprocess
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gtf', type=Path, required=True)
    p.add_argument('--bam', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--threads', type=int, default=1)
    args = p.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    saf = args.output.parent / 'genes.saf'
    n = 0
    with args.gtf.open() as source, saf.open('w') as dest:
        writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
        writer.writerow(['GeneID', 'Chr', 'Start', 'End', 'Strand'])
        for line in source:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 9 or fields[2] != 'gene':
                continue
            attrs = dict(re.findall(r'(\w+)\s+"([^"]*)"', fields[8]))
            gene = attrs.get('gene') or attrs.get('gene_name') or attrs.get('gene_id')
            if gene:
                writer.writerow([gene, fields[0], fields[3], fields[4], fields[6]])
                n += 1
    if not n:
        raise ValueError('No gene features found in GTF')
    subprocess.run(['featureCounts', '-T', str(args.threads), '-F', 'SAF',
                    '-a', str(saf), '-p', '--countReadPairs', '-o',
                    str(args.output), str(args.bam)], check=True)


if __name__ == '__main__':
    main()
