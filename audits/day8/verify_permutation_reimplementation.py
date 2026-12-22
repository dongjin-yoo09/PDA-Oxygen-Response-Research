"""Fresh exhaustive reimplementation in explicit matrix-header donor order.
Usage: python verify_permutation_reimplementation.py MATRIX.csv.gz CROSSWALK.csv OUTDIR [workers]
Each of the 1024 masks independently fits 10 held-out-donor models. Python 3.11+,
numpy, pandas and scikit-learn 1.8.0. Start with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1.
"""
import os, sys, hashlib, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.exceptions import ConvergenceWarning
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
matrix,crosswalk,out=map(Path,sys.argv[1:4])
workers=int(sys.argv[4]) if len(sys.argv)>4 else 1
raw=matrix.read_bytes()
assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()=="df4481ab3f953fe182de00dd3cec68f4f7d60959"
df=pd.read_csv(matrix)
hx=[c for c in df if c.endswith("_Hx")]
nx=[c.replace("_Hx","_Nx") for c in hx]
donors=[c.removesuffix("_Hx") for c in hx]
assert len(df)==33121 and len(donors)==10
H0=df[hx].to_numpy(float);N0=df[nx].to_numpy(float)
labels=df.gene_symbol_current.fillna("").astype(str).to_numpy()
valid=np.isfinite(H0).all(axis=1)&np.isfinite(N0).all(axis=1)&(H0>=0).all(axis=1)&(N0>=0).all(axis=1)&~pd.Series(labels).str.startswith("UNRESOLVED_").to_numpy()
assert valid.sum()==33117
with np.errstate(invalid="ignore",divide="ignore"):
    H=np.log2(H0+1);N=np.log2(N0+1)
diffs=H-N
full=np.empty((20,len(df)),float)
for j in range(10):
    full[2*j]=H[:,j];full[2*j+1]=N[:,j]
folds=[(np.arange(10)!=fold,np.array([2*j+offset for j in range(10) if j!=fold for offset in (0,1)]),np.array([2*fold,2*fold+1])) for fold in range(10)]
def evaluate(mask):
    signs=np.array([-1 if mask&(1<<(9-j)) else 1 for j in range(10)])
    y=np.empty(20,dtype=int)
    y[::2]=(signs==1);y[1::2]=(signs==-1)
    pred=np.zeros(20,dtype=int)
    for train,tr,te in folds:
        A=diffs[:,train]*signs[train]
        with np.errstate(divide="ignore",invalid="ignore"):
            t=np.abs(A.mean(axis=1)/(A.std(axis=1,ddof=1)/3))
        t[~np.isfinite(t)]=0;t[~valid]=0
        selected=np.argsort(-t,kind="stable")[:5]
        assert (t[selected]>0).all()
        scale=StandardScaler().fit(full[tr][:,selected])
        with warnings.catch_warnings():
            warnings.simplefilter("error",ConvergenceWarning)
            model=LogisticRegression(C=.1,max_iter=1000,solver="lbfgs").fit(scale.transform(full[tr][:,selected]),y[tr])
        pred[te]=model.predict(scale.transform(full[te][:,selected]))
    # classes remain balanced under every within-donor assignment
    return mask,int((pred==y).sum())
if __name__=="__main__":
    assert sklearn.__version__=="1.8.0"
    out.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(max_workers=workers,mp_context=get_context("fork")) as pool:
        rows=[]
        for i,row in enumerate(pool.map(evaluate,range(1024),chunksize=8)):
            rows.append(row)
            if (i+1)%128==0:print("Completed",i+1,flush=True)
    p=pd.DataFrame(rows,columns=["reimplementation_assignment_id","fresh_correct"])
    cross=pd.read_csv(crosswalk)
    result=cross.merge(p,on="reimplementation_assignment_id",validate="one_to_one")
    result["fresh_match"]=result.fresh_correct==result.reimplementation_correct
    result.to_csv(out/"fresh_permutation_verification.csv",index=False)
    print("Fresh matches:",int(result.fresh_match.sum()),"/",len(result))
    print("Exact p:",(p.fresh_correct>=p.loc[p.reimplementation_assignment_id==0,"fresh_correct"].iloc[0]).mean())
    assert result.fresh_match.all()
