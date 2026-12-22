"""Audit the historical GO export against its metadata; do not refit enrichment."""
from pathlib import Path
import argparse
import json
import pandas as pd
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("results")
p.add_argument("metadata")
p.add_argument("out")
a=p.parse_args()
out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(a.results)
meta=json.loads(Path(a.metadata).read_text())
flags=[]
for group,key in [('Higher in normoxia','upregulated'),('Higher in hypoxia','downregulated')]:
    sub=d[d.Expression_Group==group]
    m=meta[key]['genes_metadata']
    for r in sub.itertuples():
        symbols=r.Contributing_Genes.split('; ')
        failed=sorted(set(symbols)&set(m['failed']))
        flags.append({"Expression_Group":group,"Term_ID":r.Term_ID,"Reported_Intersection_Size":r.Intersection_Size,
                     "Listed_Symbol_Count":len(symbols),"Failed_Mapping_Count":len(failed),
                     "Failed_Mapping_Symbols":"; ".join(failed)})
f=pd.DataFrame(flags)
assert len(d)==71 and len(f)==71
assert (d.Adjusted_P_Value<.05).all()
assert d.groupby("Expression_Group").size().to_dict()=={"Higher in hypoxia":37,"Higher in normoxia":34}
assert not d.duplicated(["Expression_Group","Term_ID"]).any()
# Lists with no detected failed symbol are still not independently authenticated.
f.to_csv(out/"membership_mapping_flags.csv",index=False)
d.drop(columns="Contributing_Genes").to_csv(out/"go_term_level_archive.csv",index=False)
print(f.groupby("Expression_Group").Failed_Mapping_Count.agg(terms="size",flagged=lambda x:(x>0).sum()))
print("Archived term-level results retained; gene memberships are not verified.")
