"""Reproduce the Day 13 GO verification from archived queries and saved API responses.
Run with --live to retrieve fresh API results; omit to regenerate from saved JSON.
Requires Python 3, pandas and matplotlib. No manual contributor assignments.
"""
import argparse, gzip, json, pathlib, urllib.request
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

P = pathlib.Path(__file__).resolve().parent
API = 'https://biit.cs.ut.ee/gprofiler/api/gost/profile/'
parser = argparse.ArgumentParser()
parser.add_argument('--live', action='store_true')
args = parser.parse_args()
archive = json.loads((P/'archive_metadata.json').read_text())
old = pd.read_csv(P/'archive_results.csv')
rows, comparisons, summaries = [], [], []
for key, group in [('upregulated','Higher in normoxia'),('downregulated','Higher in hypoxia')]:
    q = archive[key]['query_metadata']
    payload = json.loads((P/f'{key}_request.json').read_text())
    assert payload['query'] == q['queries']['query_1']
    if args.live:
        req = urllib.request.Request(API, data=json.dumps(payload).encode(), headers={'Content-Type':'application/json'})
        with urllib.request.urlopen(req,timeout=120) as r:
            (P/f'{key}_response.json.gz').write_bytes(gzip.compress(r.read(),mtime=0))
    data = json.loads(gzip.decompress((P/f'{key}_response.json.gz').read_bytes()))
    meta = data['meta']
    assert meta['query_metadata'] == q, 'Query settings differ from archived metadata'
    gm = meta['genes_metadata']
    mapping = gm['query']['query_1']['mapping']
    ensgs = gm['query']['query_1']['ensgs']
    reverse = {e:sorted(s for s, ids in mapping.items() if e in ids) for e in ensgs}
    assert len(ensgs) == len(set(ensgs)) and all(reverse.values())
    by_term = {}
    for t in data['result']:
        assert t['significant'] and t['p_value'] <= .05
        assert len(t['intersections']) == len(ensgs)
        members = [e for e,codes in zip(ensgs,t['intersections']) if codes]
        assert len(members) == t['intersection_size']
        row = dict(Expression_Group=group,Source=t['source'],Term_ID=t['native'],Term_Name=t['name'],
                   Adjusted_P_Value=t['p_value'],Intersection_Size=t['intersection_size'],
                   Term_Size=t['term_size'],Query_Size=t['query_size'],Effective_Domain_Size=t['effective_domain_size'],
                   Contributing_Ensembl_IDs='; '.join(members),
                   Contributing_Input_Symbols='; '.join(sorted({s for e in members for s in reverse[e]})))
        assert not set(row['Contributing_Input_Symbols'].split('; ')) & set(gm['failed'])
        assert t['native'] not in by_term
        by_term[t['native']] = row
        rows.append(row)
    selected = old[old.Expression_Group==group]
    count_matches = p_matches = overlaps = 0
    for a in selected.to_dict('records'):
        b=by_term.get(a['Term_ID'])
        assert b is not None, f"Archived term missing: {a['Term_ID']}"
        overlaps += 1
        same = all(a[c]==b[c] for c in ['Intersection_Size','Term_Size','Query_Size'])
        count_matches += same
        rel=abs(b['Adjusted_P_Value']/a['Adjusted_P_Value']-1)
        p_matches += rel<=.02
        comparisons.append(dict(Expression_Group=group,Term_ID=a['Term_ID'],Term_Name=a['Term_Name'],
            Archived_Adjusted_P=a['Adjusted_P_Value'],Rerun_Adjusted_P=b['Adjusted_P_Value'],
            Relative_P_Difference=rel,Count_Sizes_Match=same,Archived_Contributors=a['Contributing_Genes'],
            Rerun_Ensembl_IDs=b['Contributing_Ensembl_IDs'],Rerun_Input_Symbols=b['Contributing_Input_Symbols']))
    summaries.append(dict(Expression_Group=group,Database_Version=meta['version'],Server_Timestamp=meta['timestamp'],
        Query_Symbols=len(payload['query']),Failed_Symbols=len(gm['failed']),Mapped_Ensembl_IDs=len(ensgs),
        Archived_Terms=len(selected),Rerun_Terms=len(by_term),Archived_Terms_Retained=overlaps,
        All_Three_Counts_Match=count_matches,P_Within_2_Percent=p_matches))
result=pd.DataFrame(rows)
result.to_csv(P/'verified_go_results.csv',index=False)
pd.DataFrame(comparisons).to_csv(P/'archived_vs_rerun.csv',index=False)
pd.DataFrame(summaries).to_csv(P/'verification_summary.csv',index=False)
# Use the identical eight illustrative terms from the archived figure.
ids=['GO:0006259','GO:0006260','GO:0000278','GO:0007049','GO:0001666','GO:0036293','GO:0070482','GO:0005996']
sel=result.set_index('Term_ID').loc[ids].reset_index()
# Term IDs here are unique across groups for these selections.
assert len(sel)==8
fig,ax=plt.subplots(figsize=(8,4.5))
y=np.arange(len(sel))
v=-np.log10(sel.Adjusted_P_Value)
colors=['#ce792c']*4+['#4178b5']*4
ax.barh(y,v,color=colors,height=.66)
ax.set_yticks(y,sel.Term_Name)
ax.invert_yaxis()
for iy, value, (_,r) in zip(y,v,sel.iterrows()):
    ax.text(value+.08,iy,f"{r.Adjusted_P_Value:.2e} (n={r.Intersection_Size})",va='center',fontsize=9)
ax.axvline(-np.log10(.05),color='gray',ls='--',lw=1)
ax.set_xlim(0,max(v)+2.5)
ax.set_xlabel('−log₁₀(FDR-adjusted p-value)')
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
fig.savefig(P/'figure2_verified.png',dpi=300)
print(pd.DataFrame(summaries).to_string(index=False))
