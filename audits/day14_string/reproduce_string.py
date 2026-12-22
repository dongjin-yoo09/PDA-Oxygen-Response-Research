"""Audit recovered STRING edge export and compare version-specific API responses.
Run from any directory with Python 3. --live retrieves fresh network responses.
"""
from pathlib import Path
import argparse, csv, json, urllib.parse, urllib.request, time
from collections import defaultdict
from decimal import Decimal
P=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--live',action='store_true')
args=p.parse_args()
def read(name):
    with (P/name).open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def save(name,rows):
    with (P/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def pair(a,b):
    assert a!=b
    return tuple(sorted((a,b)))
archive=read('archived_string.tsv')
old={}
names={}
directions=set()
fields=list(archive[0])[4:]
for r in archive:
    a,b=r['node1_string_id'],r['node2_string_id']
    assert (a,b) not in directions
    directions.add((a,b))
    for i,n in [(a,r['#node1']),(b,r['node2'])]:
        assert i.startswith('9606.')
        assert i not in names or names[i]==n
        names[i]=n
    k=pair(a,b)
    vals={f:Decimal(r[f]) for f in fields}
    assert all(0<=v<=1 for v in vals.values())
    if k in old: assert old[k]==vals
    old[k]=vals
assert len(directions)==len(archive) and all((b,a) in directions for a,b in directions)
high={k for k,v in old.items() if v['combined_score']>=Decimal('.9')}
channels={'neighborhood_on_chromosome':'nscore','gene_fusion':'fscore','phylogenetic_cooccurrence':'pscore','coexpression':'ascore','experimentally_determined_interaction':'escore','database_annotated':'dscore','automated_textmining':'tscore'}
summaries=[]; comparisons=[]; edge_rows=[]
for version in ['12-0','12-5']:
    req=json.loads((P/f'version_{version}_request.json').read_text())
    assert set(req['identifiers'].split('\r'))==set(names)
    assert req['species']==9606 and req['required_score']==400 and req['add_nodes']==0 and req['network_type']=='functional'
    if args.live:
        base=f'https://version-{version}.string-db.org'
        with urllib.request.urlopen(base+'/api/tsv/version',timeout=60) as r: (P/f'version_{version}_metadata.tsv').write_bytes(r.read())
        time.sleep(1)
        with urllib.request.urlopen(base+'/api/tsv/network?'+urllib.parse.urlencode(req),timeout=90) as r: (P/f'version_{version}_network.tsv').write_bytes(r.read())
    meta=read(f'version_{version}_metadata.tsv')
    assert meta[0]['string_version']==version.replace('-','.')
    new={}
    for r in read(f'version_{version}_network.tsv'):
        a,b=r['stringId_A'],r['stringId_B']
        assert a in names and b in names and r['ncbiTaxonId']=='9606'
        assert names[a]==r['preferredName_A'] and names[b]==r['preferredName_B']
        k=pair(a,b)
        assert k not in new
        new[k]=r
    nh={k for k,v in new.items() if Decimal(v['score'])>=Decimal('.9')}
    both=set(old)&set(new)
    score_eq=lambda k:old[k]['combined_score']==Decimal(new[k]['score'])
    channel_eq=lambda k:all(old[k][f]==Decimal(new[k][g]) for f,g in channels.items())
    summaries.append(dict(version=version.replace('-','.'),archived_rows=len(archive),archived_unique_pairs=len(old),queried_edge_endpoint_ids=len(names),api_pairs=len(new),shared_pairs=len(both),shared_combined_scores_exact=sum(score_eq(k) for k in both),shared_all_seven_channel_scores_exact=sum(channel_eq(k) for k in both),archived_high_pairs=len(high),api_high_pairs=len(nh),high_shared=len(high&nh),high_combined_scores_exact=sum(score_eq(k) for k in high&nh),api_high_nodes=len({i for k in nh for i in k})))
    for k in sorted(set(old)|set(new)):
        comparisons.append(dict(version=version.replace('-','.'),protein_a=names[k[0]],protein_b=names[k[1]],id_a=k[0],id_b=k[1],archived_score=str(old[k]['combined_score']) if k in old else '',api_score=new[k]['score'] if k in new else '',archived_high=k in high,api_high=k in nh,combined_score_exact=score_eq(k) if k in both else '',seven_channel_scores_exact=channel_eq(k) if k in both else ''))
    if version=='12-5':
        for k in sorted(nh):
            edge_rows.append(dict(protein_a=names[k[0]],protein_b=names[k[1]],id_a=k[0],id_b=k[1],score=new[k]['score']))
        adjacency=defaultdict(set)
        for a,b in nh: adjacency[a].add(b);adjacency[b].add(a)
        pending=set(adjacency); component=[]
        while pending:
            reached=set();stack=[min(pending)]
            while stack:
                n=stack.pop()
                if n in reached:continue
                reached.add(n);stack.extend(adjacency[n]-reached)
            pending-=reached
            component.append({'proteins':'; '.join(sorted(names[i] for i in reached)),'nodes':len(reached),'edges':sum(len(adjacency[n]) for n in reached)//2})
        component.sort(key=lambda x:-x['nodes'])
        save('high_confidence_components.csv',component)
save('verification_summary.csv',summaries)
save('pair_comparison.csv',comparisons)
save('verified_high_confidence_edges.csv',edge_rows)
for s in summaries: print(s)
