#!/usr/bin/env python3
"""Local GSE109887 matrix -> native-scale whole-transcriptome TSV and sample audit."""
import argparse,csv,gzip,json,math,re
from pathlib import Path
from collections import defaultdict,Counter

def clean(s): return re.sub(r'\s+',' ',str(s).replace('\u00a0',' ')).strip()
def prepare(matrix,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    meta=defaultdict(list)
    with gzip.open(matrix,'rt',newline='') as f:
        for line in f:
            if line.strip()=='!series_matrix_table_begin':break
            if line.startswith('!Sample_'):
                z=next(csv.reader([line],delimiter='\t'));meta[z[0][8:]].append(z[1:])
        else:raise ValueError('Missing series begin marker')
        header=next(csv.reader([next(f)],delimiter='\t'));ids=header[1:]
        if len(set(ids))!=len(ids) or meta['geo_accession'][0]!=ids:raise ValueError('GSM ordering/duplicates')
        rows=[]
        for i,gsm in enumerate(ids):
            d={}
            for a in meta.get('characteristics_ch1',[]):
                k,sep,v=clean(a[i]).partition(':')
                if sep:d[k.lower()]=clean(v)
            raw=d.get('disease state','').lower()
            group={'ad':'AD','control':'Control'}.get(raw)
            if not group:raise ValueError('Unknown disease state for '+gsm+': '+raw)
            tissue=d.get('tissue','')
            if 'middle temporal gyrus' not in tissue.lower():raise ValueError('Unexpected tissue: '+tissue)
            # Do not invent donor identities from SAMPLE/rep labels.
            donor=next((d[k] for k in ('donor id','subject id','individual','donor') if d.get(k)), '')
            rows.append(dict(Sample=gsm,Group=group,Age=d.get('age',''),Sex=d.get('gender',d.get('sex','')),
                             Donor=donor,Donor_resolved=bool(donor),Region='MTG',Title=meta['title'][0][i]))
        sums={};counts=Counter();rawmap=[];done=False
        for z in csv.reader(f,delimiter='\t'):
            if not z:continue
            if z[0].strip()=='!series_matrix_table_end':done=True;break
            if len(z)!=len(header):raise ValueError('Expression width mismatch')
            raw=clean(z[0]);gene=raw.upper()
            if not gene or gene in ('NA','---','-') or re.search(r'///|[;|]',gene):continue
            vals=[float(x) for x in z[1:]]
            if not all(math.isfinite(x) for x in vals):raise ValueError('Nonfinite native expression: '+gene)
            if gene not in sums:sums[gene]=[0.]*len(ids)
            sums[gene]=[a+b for a,b in zip(sums[gene],vals)];counts[gene]+=1
            rawmap.append(dict(Original_ID=raw,Gene=gene))
        if not done:raise ValueError('Missing series end marker')
    if Counter(r['Group'] for r in rows)!=Counter(AD=46,Control=32):raise ValueError('Expected 46 AD / 32 Control arrays; review cohort')
    def write(name,rows,fields):
        with (out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    write('metadata.csv',rows,list(rows[0]))
    write('identifier_audit.csv',rawmap,['Original_ID','Gene'])
    write('aggregation_audit.csv',[dict(Gene=g,N_rows=counts[g]) for g in sorted(sums)],['Gene','N_rows'])
    with (out/'native_expression.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['Gene']+ids)
        for g in sorted(sums):w.writerow([g]+[v/counts[g] for v in sums[g]])
    (out/'processing_headers.json').write_text(json.dumps(meta.get('data_processing',[]),ensure_ascii=False))
    print(f'GSE109887 prepared: {len(sums)} gene IDs x {len(ids)} arrays; 46 AD / 32 Control. Donor independence NOT_CERTIFIED.',flush=True)
    return rows,sums
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--matrix',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();prepare(a.matrix,a.out)
