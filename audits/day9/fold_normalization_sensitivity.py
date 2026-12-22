"""Exploratory observed-label sensitivity to training-only normalization reference.
Inputs: pinned MATRIX.csv.gz FEATURES.csv OUTPUT.csv.
Integer candidates are inferred from normalized counts, not independently obtained raw counts.
"""
import sys, hashlib, warnings
from pathlib import Path
import pandas as pd
import numpy as np
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.exceptions import ConvergenceWarning
matrix,features,out=map(Path,sys.argv[1:4])
raw=matrix.read_bytes()
assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()=="df4481ab3f953fe182de00dd3cec68f4f7d60959"
d=pd.read_csv(matrix);hx=[c for c in d if c.endswith("_Hx")];nx=[c.replace("_Hx","_Nx") for c in hx]
X=d[hx+nx].to_numpy();sf=1/np.array([v[v>0].min() for v in X.T])
K=np.rint(X*sf).astype(np.int64)
assert np.max(np.abs(X*sf-K))<.001
valid=~d.gene_symbol_current.str.startswith("UNRESOLVED_").to_numpy()
y=np.r_[np.ones(10,int),np.zeros(10,int)]
archive=pd.read_csv(features)
rows=[]
for i in range(10):
    tr=np.array([j for j in range(20) if j not in (i,i+10)])
    te=np.array([i,i+10]);ref=(K[:,tr]>0).all(axis=1)
    gm=np.exp(np.log(K[ref][:,tr]).mean(1))
    # Each test sample's factor is evaluated against the fixed training-only reference.
    # Zero test counts contribute no defined log ratio and are omitted.
    factors=[]
    for j in range(20):
        v=K[ref,j];pos=v>0
        factors.append(np.exp(np.median(np.log(v[pos])-np.log(gm[pos]))))
    L=np.log2(K/np.array(factors)+1)
    Z=L[:,:10]-L[:,10:]
    A=Z[:,np.arange(10)!=i];sd=A.std(1,ddof=1)
    t=np.abs(np.divide(A.mean(1),sd/3,out=np.zeros(len(d)),where=sd>0))
    t[~valid|~np.isfinite(t)]=0
    k=np.argsort(-t,kind="stable")[:5]
    scaler=StandardScaler().fit(L[k][:,tr].T)
    with warnings.catch_warnings():
        warnings.simplefilter("error",ConvergenceWarning)
        model=LogisticRegression(C=.1,max_iter=1000,solver="lbfgs").fit(scaler.transform(L[k][:,tr].T),y[tr])
    pred=model.predict(scaler.transform(L[k][:,te].T))
    donor=hx[i].removesuffix("_Hx")
    genes=d.gene_symbol_current.iloc[k].tolist()
    archived=archive[archive.Held_Out_Donor==donor].sort_values("Feature_Rank").Gene.tolist()
    rows.append(dict(donor=donor,training_reference_rows=int(ref.sum()),hypoxia_prediction=int(pred[0]),normoxia_prediction=int(pred[1]),correct=int((pred==y[te]).sum()),matching_feature_ranks=sum(a==b for a,b in zip(genes,archived)),selected_genes=";".join(genes),hypoxia_factor=factors[i],normoxia_factor=factors[i+10]))
p=pd.DataFrame(rows);p.to_csv(out,index=False)
print("Correct:",p.correct.sum(),"/20; feature rank matches:",p.matching_feature_ranks.sum(),"/50")
