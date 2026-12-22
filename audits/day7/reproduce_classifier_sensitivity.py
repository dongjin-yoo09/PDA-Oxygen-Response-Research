"""Observed-label sensitivity, fixed grid; no parameter selection.
Usage: python reproduce_classifier_sensitivity.py MATRIX.csv.gz ARCHIVED_FEATURES.csv OUTDIR
"""
import sys, warnings, hashlib, json, platform
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.exceptions import ConvergenceWarning

matrix, archive, out = map(Path,sys.argv[1:4])
out.mkdir(parents=True,exist_ok=True)
raw=matrix.read_bytes()
blob=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
assert blob=="df4481ab3f953fe182de00dd3cec68f4f7d60959"
df=pd.read_csv(matrix)
arch=pd.read_csv(archive)
hx=[c for c in df.columns if c.endswith('_Hx')]
nx=[c.replace('_Hx','_Nx') for c in hx]
donors=[c.removesuffix('_Hx') for c in hx]
assert len(df)==33121 and len(donors)==10
H0=df[hx].to_numpy(float);N0=df[nx].to_numpy(float)
labels=df.gene_symbol_current.fillna('').astype(str).to_numpy()
valid=(np.isfinite(H0).all(axis=1)&np.isfinite(N0).all(axis=1)&(H0>=0).all(axis=1)&(N0>=0).all(axis=1)&~pd.Series(labels).str.startswith('UNRESOLVED_').to_numpy())
assert valid.sum()==33117
with np.errstate(invalid='ignore',divide='ignore'):
    H=np.log2(H0+1);N=np.log2(N0+1)
diff=H-N
full=np.empty((20,len(df)))
for j in range(10):full[2*j]=H[:,j];full[2*j+1]=N[:,j]
y=np.tile([1,0],10) # Hx=1, Nx=0
ks=[1,3,5,10,20,50]
cs=[.01,.1,1,10,100]
predictions=[];selected_rows=[];baseline=[]
for fold in range(10):
    train=np.arange(10)!=fold
    A=diff[:,train]
    with np.errstate(divide='ignore',invalid='ignore'):
        t=np.abs(A.mean(axis=1)/(A.std(axis=1,ddof=1)/3))
    t[~np.isfinite(t)]=0
    t[~valid]=0
    rank=np.argsort(-t,kind='stable')
    assert (t[rank[:max(ks)]]>0).all()
    tr=np.array([2*j+offset for j in range(10) if j!=fold for offset in (0,1)])
    te=np.array([2*fold,2*fold+1])
    assert not set(tr)&set(te)
    for i,k in enumerate(rank[:max(ks)],1):
        selected_rows.append(dict(held_out_donor=donors[fold],feature_rank=i,gene=labels[k],absolute_paired_t=t[k]))
        if i<=5:baseline.append(dict(Held_Out_Donor=donors[fold],Feature_Rank=i,Gene=labels[k],Absolute_Paired_T=t[k]))
    for k in ks:
        chosen=rank[:k]
        scaler=StandardScaler().fit(full[tr][:,chosen])
        Xtr=scaler.transform(full[tr][:,chosen]);Xte=scaler.transform(full[te][:,chosen])
        for C in cs:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always",ConvergenceWarning)
                clf=LogisticRegression(C=C,max_iter=1000,solver="lbfgs").fit(Xtr,y[tr])
            converged=not any(issubclass(x.category,ConvergenceWarning) for x in w)
            pred=clf.predict(Xte);prob=clf.predict_proba(Xte)[:,1]
            for q,j in enumerate(te):
                predictions.append(dict(k=k,C=C,donor=donors[fold],condition="Hx" if y[j]==1 else "Nx",label=int(y[j]),prediction=int(pred[q]),probability_hypoxia=float(prob[q]),converged=converged,n_iter=int(clf.n_iter_[0])))
baseline=pd.DataFrame(baseline).merge(arch,on=["Held_Out_Donor","Feature_Rank"],suffixes=("_rerun","_archive"),validate="one_to_one")
assert len(baseline)==50 and (baseline.Gene_rerun==baseline.Gene_archive).all()
assert np.allclose(baseline.Absolute_Paired_T_rerun,baseline.Absolute_Paired_T_archive,atol=1e-8,rtol=1e-8)
pred=pd.DataFrame(predictions)
summary=[]
for (k,C),g in pred.groupby(["k","C"]):
    assert len(g)==20 and len(g[["donor","condition"]].drop_duplicates())==20
    tn,fp,fn,tp=confusion_matrix(g.label,g.prediction,labels=[0,1]).ravel()
    correct=(g.label==g.prediction)
    donor_correct=g.assign(correct=correct).groupby("donor").correct.sum()
    summary.append(dict(k=k,C=C,correct=int(correct.sum()),balanced_accuracy=balanced_accuracy_score(g.label,g.prediction),both_correct_donors=int((donor_correct==2).sum()),tn=tn,fp=fp,fn=fn,tp=tp,all_converged=bool(g.converged.all())))
summary=pd.DataFrame(summary)
assert len(summary)==30
assert summary.query("k==5 and C==0.1").correct.iloc[0]==20
for name,data in [("sensitivity_grid.csv",summary),("held_out_predictions.csv",pred),("fold_ranked_features.csv",pd.DataFrame(selected_rows)),("baseline_feature_check.csv",baseline)]:
    data.to_csv(out/name,index=False)
(out/"environment.json").write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scikit_learn=sklearn.__version__,matrix_git_blob=blob,grid={"k":ks,"C":cs},donors=donors),indent=2)+"\n")
print(summary.to_string(index=False))
print("Accuracy grid:");print(summary.pivot(index="k",columns="C",values="correct").to_string())
print("Baseline t statistic max discrepancy",abs(baseline.Absolute_Paired_T_rerun-baseline.Absolute_Paired_T_archive).max())
print("Incorrect predictions by donor",pred.loc[pred.label!=pred.prediction].groupby("donor").size().to_dict())
