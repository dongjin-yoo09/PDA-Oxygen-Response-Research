"""Verify GSE154427 transcript extraction, Welch tests and four-test BH correction.
Run from any directory with Python 3, numpy and scipy. --download fetches public
GEO matrix and SOFT metadata and checks their SHA256 digests before extraction.
Without --download, use the saved six-sample extract and metadata.
"""
from pathlib import Path
import argparse, csv, gzip, hashlib, math, urllib.request
import numpy as np
from scipy.stats import ttest_ind
P=Path(__file__).resolve().parent
GEO='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154427/'
FILES={
'GSE154427_RNA-Seq_HAEC_HUVEC_HASMC_Macrophages_RPKM.txt.gz':('suppl/','7f8d9f9bdd74bd769c87406276fcf62628ead3670c195c5f4b36e699847e9f94'),
'GSE154427_family.soft.gz':('soft/','34470eb2ae34ec1cf83ad7b595a64e1049d2ec9b47d8a550106c450c1c5cc109')}
PANEL={'EGLN3':'NM_022073','HIF1A':'NM_181054','APLN':'NM_017413','PTGES':'NM_004878'}
SAMPLES={f'GSM{4058570+j}':f'HASMC.RNA.{"control" if j<3 else "hypoxia_7h"}.rep{j%3+1}' for j in range(6)}
COLS=list(SAMPLES.values())
def read(name):
    with (P/name).open(newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
    with (P/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def extract():
    for name,(subdir,sha) in FILES.items():
        path=P/name
        if not path.exists():
            with urllib.request.urlopen(GEO+subdir+name,timeout=120) as r:path.write_bytes(r.read())
        assert hashlib.sha256(path.read_bytes()).hexdigest()==sha, f'Unexpected source bytes: {name}'
    meta={}
    with gzip.open(P/'GSE154427_family.soft.gz','rt') as f:
        gsm=None
        for line in f:
            if line.startswith('^'):gsm=line.strip().split(' = ')[-1] if line.startswith('^SAMPLE = ') else None
            if gsm in SAMPLES and line.startswith('!Sample_'):
                k,v=line.rstrip().split(' = ',1) if ' = ' in line else (None,None)
                if k:meta.setdefault(gsm,{}).setdefault(k,[]).append(v)
    sample_rows=[]
    for gsm,title in SAMPLES.items():
        m=meta[gsm]
        assert m['!Sample_title']==[title]
        assert m['!Sample_source_name_ch1']==['human aortic smooth muscle cells']
        assert 'timepoint: 7 hours' in m['!Sample_characteristics_ch1']
        group='Control' if 'control' in title else 'Hypoxia'
        assert f'stimulus: {group}' in m['!Sample_characteristics_ch1']
        assert m['!Sample_library_strategy']==['RNA-Seq']
        sample_rows.append(dict(GSM=gsm,Matrix_Column=title,Cell_Type='human aortic smooth muscle cells',Stimulus=group,Timepoint='7 hours',Library_Strategy='RNA-Seq'))
    save('sample_metadata.csv',sample_rows)
    seen={}
    with gzip.open(P/'GSE154427_RNA-Seq_HAEC_HUVEC_HASMC_Macrophages_RPKM.txt.gz','rt',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        assert len(reader.fieldnames)==len(set(reader.fieldnames)) and set(COLS)<=set(reader.fieldnames)
        for r in reader:
            tid=r['Transcript/RepeatID']
            if tid not in PANEL.values(): continue
            assert tid not in seen
            gene=next(k for k,v in PANEL.items() if v==tid)
            assert r['Annotation/Divergence'].split('|')[0]==gene
            assert all(math.isfinite(float(r[c])) and float(r[c])>=0 for c in COLS)
            seen[tid]=dict(Gene=gene,Transcript=tid,**{c:r[c] for c in COLS})
    assert set(seen)==set(PANEL.values())
    save('sample_rpkm.csv',[seen[t] for t in PANEL.values()])
p=argparse.ArgumentParser()
p.add_argument('--download',action='store_true')
args=p.parse_args()
if args.download:extract()
meta=read('sample_metadata.csv')
assert [(r['GSM'],r['Matrix_Column']) for r in meta]==list(SAMPLES.items())
old={r['Transcript']:r for r in read('archived_summary.csv')}
rows=[]
for r in read('sample_rpkm.csv'):
    gene,tid=r['Gene'],r['Transcript']
    assert PANEL[gene]==tid
    a=np.array([float(r[c]) for c in COLS[:3]])
    b=np.array([float(r[c]) for c in COLS[3:]])
    t=ttest_ind(b,a,equal_var=False)
    rows.append(dict(Gene=gene,Transcript=tid,Control_Mean=float(a.mean()),Hypoxia_Mean=float(b.mean()),Mean_Difference=float(b.mean()-a.mean()),Log2FC=float(np.log2(b.mean()/a.mean())),Welch_t_statistic=float(t.statistic),P_value=float(t.pvalue)))
assert len(rows)==4 and {r['Transcript'] for r in rows}==set(PANEL.values())
order=sorted(range(4),key=lambda i:rows[i]['P_value'])
running=1.
for k in range(3,-1,-1):
    i=order[k];running=min(running,rows[i]['P_value']*4/(k+1));rows[i]['Adjusted_P_value']=running
comparisons=[]
for r in rows:
    r['Significant_Raw']=r['P_value']<.05
    r['Significant_Adjusted']=r['Adjusted_P_value']<.05
    a=old[r['Transcript']]
    fields=['Control_Mean','Hypoxia_Mean','Mean_Difference','Log2FC','Welch_t_statistic','P_value','Adjusted_P_value']
    delta={f:abs(float(a[f])-r[f]) for f in fields}
    comparisons.append(dict(Gene=r['Gene'],Transcript=r['Transcript'],**{f+'_absolute_difference':delta[f] for f in fields},All_Match_1e_10=all(v<1e-10 for v in delta.values())))
save('verified_external_results.csv',rows)
save('archived_vs_verified.csv',comparisons)
assert all(r['All_Match_1e_10'] for r in comparisons)
for r in rows:print(r)
