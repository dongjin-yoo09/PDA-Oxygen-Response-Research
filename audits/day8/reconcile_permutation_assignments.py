"""Audit historical assignment labels against archived reimplementation.
Usage: python reconcile_permutation_assignments.py MATRIX.csv.gz HISTORICAL.csv RERUN.csv OUTDIR
No model fit is required for the mapping audit. Requires pandas and numpy.
"""
import sys, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
matrix, historical, rerun, out=map(Path,sys.argv[1:5])
out.mkdir(parents=True,exist_ok=True)
raw=matrix.read_bytes()
blob=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
assert blob=="df4481ab3f953fe182de00dd3cec68f4f7d60959"
header=pd.read_csv(matrix,nrows=0).columns
donors=[c.removesuffix("_Hx") for c in header if c.endswith("_Hx")]
assert len(donors)==10
a=pd.read_csv(historical).sort_values("Assignment_ID").reset_index(drop=True)
r=pd.read_csv(rerun).sort_values("Assignment_ID").reset_index(drop=True)
assert a.Assignment_ID.tolist()==r.Assignment_ID.tolist()==list(range(1024))
def counts(x):
    z=np.asarray(x,dtype=float)*20
    assert np.allclose(z,np.rint(z),rtol=0,atol=1e-9)
    return np.rint(z).astype(int)
A=counts(a.Balanced_Accuracy);R=counts(r.Balanced_Accuracy_Rerun)
assert np.array_equal(A,counts(r.Balanced_Accuracy_Archived))
assert np.array_equal(np.sort(A),np.sort(R))
assert np.array_equal(A,A[::-1]) and np.array_equal(R,R[::-1])
def bit(p):return 1<<(9-p)
for i,row in a.iterrows():
    signs=[int(x) for x in row.Label_Assignment.split(",")]
    assert len(signs)==10 and all(x in (-1,1) for x in signs)
    assert sum(bit(j) for j,x in enumerate(signs) if x==-1)==i
    assert sum(x==-1 for x in signs)==row.Donors_Swapped
def remap(i,m):return sum(bit(m[j]) for j in range(10) if i&bit(j))
# Exhaustive one-to-one donor-position mappings, pruned only by necessary
# equalities for singleton/pair label swaps. Every exact mapping must pass.
candidates=[]
def search(m,used):
    p=len(m)
    if p==10:
        aligned=np.array([R[remap(i,m)] for i in range(1024)])
        candidates.append((list(m),int((aligned==A).sum())))
        return
    for j in range(10):
        if j in used or A[bit(p)]!=R[bit(j)]:continue
        if any(A[bit(q)|bit(p)]!=R[bit(m[q])|bit(j)] for q in range(p)):continue
        search(m+[j],used|{j})
search([],set())
exact=[m for m,n in candidates if n==1024]
assert len(exact)==1
m=exact[0]
inferred=[donors[j] for j in m]
assert inferred==sorted(donors)
rows=[]
for i,row in a.iterrows():
    j=remap(i,m)
    names=[inferred[p] for p in range(10) if i&bit(p)]
    assert set(names)=={donors[p] for p in range(10) if j&bit(p)}
    rows.append(dict(archived_assignment_id=i,reimplementation_assignment_id=j,swapped_donors=";".join(names),archived_correct=int(A[i]),reimplementation_correct=int(R[j]),archived_balanced_accuracy=A[i]/20,reimplementation_balanced_accuracy=R[j]/20,match=bool(A[i]==R[j])))
assert len(set(x["reimplementation_assignment_id"] for x in rows))==1024
pd.DataFrame(rows).to_csv(out/"assignment_crosswalk.csv",index=False)
pd.DataFrame(dict(archived_position=range(1,11),inferred_archived_donor=inferred,reimplementation_position=[j+1 for j in m])).to_csv(out/"donor_order_crosswalk.csv",index=False)
summary=dict(matrix_git_blob=blob,reimplementation_order=donors,inferred_archived_order=inferred,unmapped_matches=int((A==R).sum()),mapped_matches=int(sum(x["match"] for x in rows)),candidates_passing_singleton_pair_constraints=len(candidates),exact_mappings=len(exact),median=float(np.median(R)/20),perfect_assignments_archived=np.flatnonzero(A==20).tolist(),perfect_assignments_reimplementation=np.flatnonzero(R==20).tolist(),exact_p=float((R>=R[0]).mean()))
(out/"mapping_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary,indent=2))
