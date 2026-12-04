#!/usr/bin/env python3
"""Generate a portable HTML report and optional FastQC ZIP."""
import argparse
import base64
import html
import json
import os
from datetime import datetime, timezone
from pathlib import Path
import zipfile
import pandas as pd
import plotly.graph_objects as go
from plotly.offline import get_plotlyjs


def main():
    p=argparse.ArgumentParser()
    p.add_argument('input',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--sample',required=True)
    p.add_argument('--fastqc-dir',type=Path)
    p.add_argument('--gene-counts',type=Path)
    p.add_argument('--threshold',type=float,default=.4)
    args=p.parse_args()
    generated_at = datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    conversion_state = os.environ.get('VACS_CHROM_CONVERSION', 'unknown')
    conversion_count = os.environ.get('VACS_CHROM_CONVERSION_COUNT', '0')
    if conversion_state == 'performed':
        conversion_text = f'NCBI chromosome names converted to chr-style identifiers ({conversion_count} occurrences).'
    elif conversion_state == 'not_required':
        conversion_text = 'Chromosome name conversion was not required.'
    else:
        conversion_text = 'Chromosome name conversion information unavailable.'
    df=pd.read_csv(args.input,low_memory=False)
    if 'normalized_final_score' not in df: raise ValueError('Missing normalized_final_score')
    args.output.parent.mkdir(parents=True,exist_ok=True)
    priority=df[df.normalized_final_score.ge(args.threshold)].copy()
    priority.to_csv(args.output.parent/'prioritized_variants.csv',index=False)
    fastqc=args.output.parent/'fastqc_reports.zip'
    if args.fastqc_dir and args.fastqc_dir.exists():
        files=[x for x in args.fastqc_dir.rglob('*') if x.is_file() and (x.suffix in ('.html','.zip','.txt') or x.name.endswith('fastqc_data.txt'))]
        if files:
            with zipfile.ZipFile(fastqc,'w',compression=zipfile.ZIP_DEFLATED) as z:
                for x in files: z.write(x,x.relative_to(args.fastqc_dir))
    values=pd.to_numeric(df.normalized_final_score,errors='coerce').dropna()
    fig=go.Figure(go.Histogram(x=values,nbinsx=50,marker_color='#6F88BE'))
    fig.update_layout(title='VaCS distribution',xaxis_title='VaCS',yaxis_title='Variant count (log scale)',yaxis_type='log',template='plotly_white',height=380,margin=dict(l=50,r=20,t=50,b=50))
    for threshold,color in ((.4,'#f59e0b'),(.5,'#ef4444')):
        fig.add_vline(x=threshold,line_dash='dash',line_color=color)
    plot=fig.to_html(full_html=False,include_plotlyjs=False,div_id='riskplot')
    column_labels = {
        'GENEINFO_resolved': 'Gene',
        'CHROM': 'Chromosome',
        'POS': 'Position',
        'REF': 'Reference',
        'ALT': 'Alternate',
        'LOCATION': 'Genomic location',
        'EXONorINTRON': 'Exon / intron',
        'VEP_CONSEQ': 'Variant consequence',
        'ClinVar_Pathogenicity': 'ClinVar classification',
        'Cosmic_GeneCensusTier': 'Cancer Gene Census tier',
        'Cosmic_somaticStatus': 'COSMIC somatic status',
        'AlphaMissense_Pathogenicity': 'AlphaMissense classification',
        'intOGen_variantType': 'intOGen variant type',
        'AD_DP': 'Allele depth (AD/DP)',
        'normalized_final_score': 'VaCS',
    }
    cols = list(column_labels)
    display = [c for c in cols if c == 'AD_DP' or c in df.columns]
    # AD is the alternate allele read count in this pipeline; DP is total depth.
    # Keep the source AD and DP columns unchanged in the embedded records.
    if 'AD' not in df.columns or 'DP' not in df.columns:
        display = [c for c in display if c != 'AD_DP']
    # Embed all scored variants so filters can operate below the default threshold.
    data=json.dumps(json.loads(df.where(pd.notna(df),None).to_json(orient='records')),ensure_ascii=False).replace('<','\\u003c').replace('>','\\u003e').replace('&','\\u0026')
    # Per-gene noisy-OR, matching the original gamma=2 calculation.
    gene_field = 'GENEINFO_resolved' if 'GENEINFO_resolved' in df.columns else ('GENEINFO' if 'GENEINFO' in df.columns else ('gene' if 'gene' in df.columns else None))
    gene_records = []
    if gene_field:
        work = df.copy()
        work['_gene'] = work[gene_field].fillna('').astype(str).str.strip()
        work['_score'] = pd.to_numeric(work['normalized_final_score'], errors='coerce').clip(0, 1)
        work = work.loc[~work['_gene'].str.lower().isin(['', '-', '.', 'nan', 'none']) & work['_score'].notna()]
        for gene, group in work.groupby('_gene', sort=False):
            import numpy as np
            scores = group['_score'].to_numpy(dtype=float)
            gene_score = float(-np.expm1(np.log1p(-(scores ** 2)).sum()))
            variants = []
            for _, row in group.sort_values('_score', ascending=False).iterrows():
                identifier = str(row.get('identifier_variant') or '').strip()
                if not identifier or identifier.lower() in ('nan', 'none'):
                    identifier = f"{row.get('CHROM', '?')}:{row.get('POS', '?')} {row.get('REF', '?')}>{row.get('ALT', '?')}"
                variants.append({'variant': identifier, 'score': float(row['_score'])})
            gene_records.append({'gene': gene, 'score': gene_score, 'count': len(group), 'variants': variants})
        gene_records.sort(key=lambda r: r['score'], reverse=True)
    pd.DataFrame(
        [{'gene': r['gene'], 'gVaCS': r['score'], 'number_of_variants': r['count']}
         for r in gene_records],
        columns=['gene', 'gVaCS', 'number_of_variants']
    ).to_csv(args.output.parent / 'gene_scores.csv', index=False)
    gene_data = json.dumps(gene_records, ensure_ascii=False).replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')
    sample_card = ''
    sample_section = ''
    if args.gene_counts is not None:
        counts = pd.read_csv(args.gene_counts, sep='\t', comment='#')
        if counts.shape[1] != 7 or 'Geneid' not in counts.columns:
            raise ValueError('Expected a single-sample featureCounts table')
        detected = int(pd.to_numeric(counts.iloc[:, -1], errors='raise').ge(10).sum())
        cumulative = sum(g['score'] for g in gene_records)
        sample_score = cumulative / detected if detected else None
        formatted = f'{sample_score:.8g}' if sample_score is not None else 'Unavailable'
        sample_card = f'<div class="card">Sample VaCS (sVaCS)<b>{formatted}</b></div>'
        sample_section = (
            '<section><h2>Sample-level VaCS (sVaCS)</h2>'
            '<p>sVaCS = Σ<sub>g</sub> gVaCS<sub>g</sub> / N<sub>genes with count ≥10</sub></p>'
            f'<p>Detected genes (≥10 fragments): <b>{detected:,}</b> · '
            f'Cumulative gVaCS: <b>{cumulative:.8g}</b></p>'
            '<p class="muted">All scored variants contribute independently of explorer filters. '
            'Gene-body counts are obtained from HCbamout.bam using featureCounts.</p>'
            + ('<p>No genes met the detection threshold; sVaCS is undefined.</p>' if not detected else '')
            + '</section>')
        pd.DataFrame([{'sample': args.sample, 'detected_genes': detected,
                       'cumulative_gVaCS': cumulative, 'sVaCS': sample_score}]).to_csv(
            args.output.parent / 'sample_score.csv', index=False)
    full_csv=args.input.name
    if args.input.resolve().parent != args.output.resolve().parent:
        import shutil
        shutil.copyfile(args.input,args.output.parent/full_csv)
    qc_button='<a class="button" href="fastqc_reports.zip" download>Download FastQC reports</a>' if fastqc.exists() else '<span class="muted">FastQC reports unavailable</span>'
    weights = {
        'AlphaMissense': {'Continuous score': '0–1'},
        'ClinVar': {'Pathogenic': 1, 'Likely pathogenic': .9, 'Uncertain / conflicting': .5, 'Benign': 0},
        'COSMIC': {'Confirmed somatic': 1, 'Reported somatic': .5, 'Unknown origin': .25},
        'intOGen': {'Driver': 1, 'Passenger': .5},
        'Location': {'Exon': 1, 'Intron': .5, 'Intergenic': 0},
        'Gene': {'Tier 1': 2, 'Tier 2': 1.5, 'Other': 1},
        'VEP': {'Loss of function': 2, 'Missense': 1.5, 'Synonymous': .1, 'UTR': .5, 'Splice region / intronic': .7, 'Noncoding / regulatory': .3, 'Unknown': 1},
    }
    weight_rows = ''.join(
        f'<tr><td>{html.escape(group)}</td><td>{html.escape(label)}</td><td>{html.escape(str(value))}</td></tr>'
        for group, entries in weights.items() for label, value in entries.items())
    scoring_section = ('<section><h2>Scoring configuration</h2><p><b>Default weights</b> · Maximum score: 12</p>'
                       '<p>VaCS = (pathogenicity + location × gene) × effect / 12</p>'
                       '<details><summary>View annotation weights</summary><table><thead><tr><th>Source</th><th>Annotation</th><th>Weight</th></tr></thead><tbody>'
                       + weight_rows + '</tbody></table></details></section>')
    page='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Variant analysis — SAMPLE</title>
<style>body{font:15px system-ui,sans-serif;color:#172033;background:#f5f7fb;margin:0}main{max-width:1300px;margin:30px auto;padding:0 24px}section{background:white;padding:22px;margin:20px 0;border:1px solid #e4e8ef;border-radius:12px}h1{margin-bottom:5px}.muted{color:#64748b}.cards{display:flex;gap:14px;flex-wrap:wrap}.card{background:white;border:1px solid #e4e8ef;border-radius:12px;padding:18px;min-width:170px}.card b{display:block;font-size:28px}.button{display:inline-block;padding:10px 14px;background:#234e85;color:white;text-decoration:none;border-radius:7px;margin:5px}input,select{padding:9px;border:1px solid #cbd5e1;border-radius:6px;margin:4px}table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:9px;border-bottom:1px solid #e5e7eb;text-align:left}th{background:#f1f5f9;position:sticky;top:0}tr:hover{background:#f8fafc;cursor:pointer}.tablewrap{overflow:auto;max-height:650px}#detail{max-height:560px;overflow:auto;background:#f8fafc;border:1px solid #e4e8ef;border-radius:8px}#detail table{font-size:13px}#detail td:first-child{font-weight:600;width:38%;min-width:180px;color:#334155}#detail td:last-child{overflow-wrap:anywhere;white-space:pre-wrap}#detail tr:hover{cursor:default}label{display:inline-block;margin:5px}.score-mid{background:#fff4bb!important}.score-high{background:#ffdbad!important}.score-top{background:#f7c4c4!important}.gene-score{font-weight:700;text-align:center;min-width:90px}.gene-variants{min-width:320px;line-height:2.1}.variant-chip{display:inline-block;padding:1px 7px;margin:2px 5px 2px 0;border-radius:5px;border:1px solid #e2e8f0;white-space:nowrap}.gene-table td{vertical-align:top}.gene-table tr:hover{cursor:default}</style><script>PLOTLY</script></head><body><main><h1>Variant analysis report</h1><p class="muted">Sample: SAMPLE · Default minimum score: THRESHOLD · PASS variants, depth ≥10</p><p class="muted">Generated: REPORTGENERATED · CHROMCONVERSION</p>
<div class="cards"><div class="card">Variants scored<b>TOTAL</b></div><div class="card">Score ≥0.4<b>COUNT04</b></div><div class="card">Score ≥0.5<b>COUNT05</b></div>SAMPLECARD</div>
SAMPLESECTION
SCORINGCONFIG<section><h2>Risk distribution</h2>PLOT</section><section><h2>Downloads</h2><button id="downloadreport" class="button" type="button">Download Report (HTML)</button><a class="button" href="CSVFILE" download>All scored variants (CSV)</a><a class="button" href="prioritized_variants.csv" download>Prioritized variants (CSV)</a>QCBUTTON</section>
<section><h2>Variant explorer</h2><p class="muted">All scored variants are available. Adjust the minimum VaCS to explore lower-scoring variants. Click a row to inspect every annotation.</p>
<label>Gene / variant search <input id="search" placeholder="Gene, chromosome, position..."></label><label>Minimum score <input id="minscore" type="number" min="0" max="1" step="0.01" value="THRESHOLD"></label><label>Consequence <select id="consequence"><option value="">All</option></select></label><label>Location <select id="location"><option value="">All</option></select></label><label>Min depth <input id="depth" type="number" min="0" step="1" value="10"></label><label>Cancer Gene Tier <select id="cancertier"><option value="">All</option></select></label><button id="export" class="button">Export filtered rows</button><p id="counter"></p><label>Page size <select id="pagesize"><option>100</option><option>250</option><option>500</option><option>1000</option></select></label><button id="prev" type="button">Previous</button> <span id="pageinfo"></span> <button id="next" type="button">Next</button><div class="tablewrap"><table><thead><tr id="headers"></tr></thead><tbody id="rows"></tbody></table></div><h3>Selected variant — all annotations</h3><div id="detail"><p class="muted" style="padding:12px">Select a variant.</p></div></section>
<section><h2>Gene-level VaCS (gVaCS; noisy-OR)</h2><p class="muted">gVaCS = 1 − ∏(1 − variant VaCS²). All scored variants contribute to the gene score, independently of the variant explorer filters.</p><label>Search gene <input id="genesearch" placeholder="Gene name"></label><label>Minimum gene VaCS <input id="genemin" type="number" min="0" max="1" step="0.01" value="0"></label><label>Genes per page <select id="genepagesize"><option>50</option><option>100</option><option>250</option><option>500</option></select></label><p id="genecounter"></p><button id="geneprev" type="button">Previous</button> <span id="genepageinfo"></span> <button id="genenext" type="button">Next</button><div class="tablewrap"><table class="gene-table"><thead><tr><th>Gene</th><th>Gene VaCS</th><th>Number of variants</th><th>Variants and individual VaCS</th></tr></thead><tbody id="generows"></tbody></table></div></section>
</main><script>const geneData=GENEDATA;const data=DATA;const columns=COLUMNS;const labels=LABELS;const displayValue=(r,c)=>c==='AD_DP'?((r.AD??'–')+'/'+(r.DP??'–')):(r[c]??'–');const $=id=>document.getElementById(id);const escapeHtml=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
$('headers').innerHTML=columns.map(x=>'<th>'+escapeHtml(labels[x]||x)+'</th>').join('');
for(const [id,col] of [['consequence','consequence_bucket'],['cancertier','Cosmic_GeneCensusTier'],['location','EXONorINTRON']]){const opts=[...new Set(data.map(r=>r[col]).filter(v=>v!==null&&v!==undefined&&v!==''))].sort();$(id).innerHTML+=[...opts].map(v=>'<option value="'+escapeHtml(v)+'">'+escapeHtml(v)+'</option>').join('')}
let filtered=[],page=0;
function scoreClass(score){score=Number(score);return score>0.5?'score-top':score>0.45?'score-high':score>0.4?'score-mid':'';}
const redStops=[[255,255,255],[214,96,96],[179,12,12],[153,17,17],[76,2,2]];
function geneColor(score){const v=Math.max(0,Math.min(1,Number(score)||0))*4,lo=Math.min(3,Math.floor(v)),f=v-lo;const rgb=redStops[lo].map((x,i)=>Math.round(x+(redStops[lo+1][i]-x)*f));return `rgb(${rgb.join(',')})`;}
function renderPage(){const size=Number($('pagesize').value),start=page*size,visible=filtered.slice(start,start+size);$('counter').textContent=filtered.length.toLocaleString()+' matching variants';$('pageinfo').textContent=filtered.length?`Page ${page+1} of ${Math.ceil(filtered.length/size)}`:'No results';$('prev').disabled=page===0;$('next').disabled=start+size>=filtered.length;$('rows').innerHTML=visible.map((r,i)=>'<tr class="'+scoreClass(r.normalized_final_score)+'" data-i="'+(start+i)+'">'+columns.map(c=>'<td>'+escapeHtml(displayValue(r,c))+'</td>').join('')+'</tr>').join('');}
function refresh(){const q=$('search').value.toLowerCase(),min=Number($('minscore').value),dp=Number($('depth').value);filtered=data.filter(r=>Number(r.normalized_final_score)>=min&&Number(r.DP)>=dp&&(!q||[r.GENEINFO,r.GENEINFO_resolved,r.CHROM,r.POS,r.identifier_variant].some(x=>String(x??'').toLowerCase().includes(q)))&&(!$('consequence').value||r.consequence_bucket===$('consequence').value)&&(!$('cancertier').value||String(r.Cosmic_GeneCensusTier??'')===$('cancertier').value)&&(!$('location').value||r.EXONorINTRON===$('location').value));page=0;renderPage();}
$('prev').addEventListener('click',()=>{if(page>0){page--;renderPage();}});$('next').addEventListener('click',()=>{if((page+1)*Number($('pagesize').value)<filtered.length){page++;renderPage();}});$('pagesize').addEventListener('change',()=>{page=0;renderPage();});
$('rows').addEventListener('click',e=>{const tr=e.target.closest('tr');if(tr){const r=filtered[Number(tr.dataset.i)];$('detail').innerHTML='<table><thead><tr><th>Annotation</th><th>Value</th></tr></thead><tbody>'+Object.entries(r).map(([key,value])=>'<tr><td>'+escapeHtml(labels[key]||key)+'</td><td>'+escapeHtml(value===null||value===undefined||value===''?'–':typeof value==='object'?JSON.stringify(value):value)+'</td></tr>').join('')+'</tbody></table>'}});for(const id of ['search','minscore','depth','consequence','cancertier','location'])$(id).addEventListener('input',refresh);refresh();
let geneFiltered=geneData,genePage=0;
function renderGenes(){const size=Number($('genepagesize').value),start=genePage*size,subset=geneFiltered.slice(start,start+size);$('genecounter').textContent=geneFiltered.length.toLocaleString()+' matching genes';$('genepageinfo').textContent=geneFiltered.length?`Page ${genePage+1} of ${Math.ceil(geneFiltered.length/size)}`:'No results';$('geneprev').disabled=genePage===0;$('genenext').disabled=start+size>=geneFiltered.length;$('generows').innerHTML=subset.map(g=>{const bg=geneColor(g.score),fg=g.score>=.45?'#fff':'#172033';const variants=g.variants.map(v=>'<span class="variant-chip '+scoreClass(v.score)+'">'+escapeHtml(v.variant)+': '+v.score.toFixed(4)+'</span>').join(' ');return '<tr><td>'+escapeHtml(g.gene)+'</td><td class="gene-score" style="background:'+bg+';color:'+fg+'">'+g.score.toFixed(4)+'</td><td>'+g.count.toLocaleString()+'</td><td class="gene-variants">'+variants+'</td></tr>'}).join('');}
function refreshGenes(){const q=$('genesearch').value.trim().toLowerCase(),min=Number($('genemin').value)||0;geneFiltered=geneData.filter(g=>g.score>=min&&g.gene.toLowerCase().includes(q));genePage=0;renderGenes();}
for(const id of ['genesearch','genemin'])$(id).addEventListener('input',refreshGenes);
$('genepagesize').addEventListener('change',()=>{genePage=0;renderGenes();});
$('geneprev').addEventListener('click',()=>{if(genePage>0){genePage--;renderGenes();}});
$('genenext').addEventListener('click',()=>{if((genePage+1)*Number($('genepagesize').value)<geneFiltered.length){genePage++;renderGenes();}});
refreshGenes();
$('downloadreport').addEventListener('click',()=>{const blob=new Blob(['<!doctype html>\\n'+document.documentElement.outerHTML],{type:'text/html;charset=utf-8'});const url=URL.createObjectURL(blob);const a=document.createElement('a');a.href=url;a.download=REPORTFILENAME;a.click();setTimeout(()=>URL.revokeObjectURL(url),60000)});
$('export').addEventListener('click' ,()=>{const fields=Object.keys(data[0]||{});const quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';const csv=[fields.map(quote).join(','),...filtered.map(r=>fields.map(k=>quote(r[k])).join(','))].join('\\r\\n');const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([csv],{type:'text/csv'}));a.download='filtered_variants.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000)});
</script></body></html>'''
    substitutions={'SAMPLECARD':sample_card,'SAMPLESECTION':sample_section,'SCORINGCONFIG':scoring_section,'SAMPLE':html.escape(args.sample),'THRESHOLD':str(args.threshold),'TOTAL':f'{len(df):,}','COUNT04':f'{(values>=.4).sum():,}','COUNT05':f'{(values>=.5).sum():,}','PLOT':plot,'CSVFILE':html.escape(full_csv),'QCBUTTON':qc_button,'PLOTLY':get_plotlyjs(),'DATA':data,'COLUMNS':json.dumps(display),'LABELS':json.dumps(column_labels),'GENEDATA':gene_data,'REPORTFILENAME':json.dumps(args.output.name),'REPORTGENERATED':html.escape(generated_at),'CHROMCONVERSION':html.escape(conversion_text)}
    import re
    # Single-pass replacement prevents injected Plotly JS/HTML from being modified again.
    pattern = re.compile("|".join(re.escape(k) for k in sorted(substitutions, key=len, reverse=True)))
    page = pattern.sub(lambda match: substitutions[match.group(0)], page)
    args.output.write_text(page,encoding='utf-8')
    print(f'Report: {args.output} ({len(df):,} variants embedded; {len(priority):,} prioritized variants)')
if __name__=='__main__': main()
