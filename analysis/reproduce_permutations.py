import sys, numpy as np, pandas as pd, time
lo=int(sys.argv[1]) if len(sys.argv)>1 else 0
hi=int(sys.argv[2]) if len(sys.argv)>2 else 1024
if not (0 <= lo < hi <= 1024):
    raise ValueError("Require 0 <= lo < hi <= 1024")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import balanced_accuracy_score
start=time.monotonic()
from pathlib import Path
root=Path(__file__).resolve().parents[1]
df=pd.read_csv(root/'data/processed_human_da_expression.csv.gz')
arch=pd.read_csv(root/'data/original_permutation_assignments.csv')
feature_arch=pd.read_csv(root/'data/original_feature_selections.csv')
cols=[c for c in df.columns if c.endswith('_Hx')]
nx=[c.replace('_Hx','_Nx') for c in cols]
donors=[c.removesuffix('_Hx') for c in cols]
H=np.log2(df[cols].to_numpy(float)+1)
N=np.log2(df[nx].to_numpy(float)+1)
labels=df.gene_symbol_current.fillna('').astype(str).values
valid=(np.isfinite(H).all(axis=1)&np.isfinite(N).all(axis=1)&~pd.Series(labels).str.startswith('UNRESOLVED_').to_numpy())
diffs=H-N
# order each donor's hypoxia sample then normoxia sample
full=np.empty((20,len(df)),float)
for j in range(10):full[2*j]=H[:,j];full[2*j+1]=N[:,j]
allrows=[];extremes=[];feat=[]
for mask in range(lo,hi):
 signs=np.array([1 if x=='1' else -1 for x in arch.iloc[mask].Label_Assignment.split(',')],dtype=int)
 y0=np.empty(20,dtype=int)
 for i,s in enumerate(signs):y0[2*i]=int(s==1);y0[2*i+1]=int(s==-1)
 preds=np.zeros(20,dtype=int)
 for fold in range(10):
  train=np.arange(10)!=fold
  A=diffs[:,train]*signs[train]
  with np.errstate(divide='ignore',invalid='ignore'):
   t=np.abs(A.mean(axis=1)/(A.std(axis=1,ddof=1)/3))
  t[~np.isfinite(t)]=0
  t[~valid]=0
  selected=np.argsort(-t,kind='stable')[:5]
  if mask==0:
   for rank,k in enumerate(selected,1):feat.append({'Held_Out_Donor':donors[fold],'Feature_Rank':rank,'Gene':labels[k],'Absolute_Paired_T':t[k]})
  tr=np.array([2*j+offset for j in range(10) if j!=fold for offset in (0,1)])
  te=np.array([2*fold,2*fold+1])
  scaler=StandardScaler().fit(full[tr][:,selected])
  xtr=scaler.transform(full[tr][:,selected]);xte=scaler.transform(full[te][:,selected])
  clf=LogisticRegression(C=0.1,max_iter=1000,solver='lbfgs').fit(xtr,y0[tr]);preds[te]=clf.predict(xte)
 ba=balanced_accuracy_score(y0,preds)
 allrows.append({'Assignment_ID':mask,'Balanced_Accuracy_Rerun':ba,'Balanced_Accuracy_Archived':arch.iloc[mask].Balanced_Accuracy,'Accuracy_Match':np.isclose(ba,arch.iloc[mask].Balanced_Accuracy,atol=1e-9)})
 if ba==1:extremes.append(mask)
 if mask in [0,1,191,832,1023]:print('check',mask,ba,'vs',arch.iloc[mask].Balanced_Accuracy,flush=True)
 if mask and mask%128==0:print('progress',mask,'seconds',round(time.monotonic()-start,1),flush=True)
result=pd.DataFrame(allrows)
result.to_csv(root / 'results' / f'permutation_recomputed_{lo}_{hi}.csv',index=False)
feat=pd.DataFrame(feat);feat.to_csv(root / 'results' / f'features_recomputed_{lo}_{hi}.csv',index=False)
comp=feat.merge(feature_arch,on=['Held_Out_Donor','Feature_Rank'],suffixes=('_rerun','_archive')) if len(feat)>0 else None
print('ELIGIBLE',valid.sum(),'INELIGIBLE',(~valid).sum())
print('feature matched',sum(comp.Gene_rerun==comp.Gene_archive),'/',len(comp),'max-t-diff',np.max(np.abs(comp.Absolute_Paired_T_rerun-comp.Absolute_Paired_T_archive))) if comp is not None else None
print('same numerical IDs before donor-order alignment:',result.Accuracy_Match.sum(),'/',len(result))
print('For donor-aligned comparisons, use audits/day8/reconcile_permutation_assignments.py')
if lo == 0 and hi == 1024:
    print('exact extremes:',extremes,'p',len(extremes)/1024)
else:
    print('Partial run: exact p-value is not computed.')
print('elapsed',time.monotonic()-start)
