"""Audit preserved source CSV against pinned processed matrix; optionally check archive features.
Usage: python audit_dataset_provenance.py MATRIX.csv.gz SOURCE.csv OUTDIR [FEATURES.csv]
Requires numpy, pandas. No refitting DESeq2 statistics, no count or identifier edits.
"""
import sys, hashlib, json, itertools
from pathlib import Path
import numpy as np
import pandas as pd
matrix, source, out=map(Path,sys.argv[1:4])
out.mkdir(parents=True,exist_ok=True)
raw=matrix.read_bytes()
blob=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
assert blob=="df4481ab3f953fe182de00dd3cec68f4f7d60959"
d=pd.read_csv(matrix)
s=pd.read_csv(source)
assert len(d)==len(s)==33121 and len(s.columns)==27
column_checks=[]
for c in s:
    if pd.api.types.is_numeric_dtype(s[c]):
        match=(s[c].eq(d[c])|(s[c].isna()&d[c].isna())).to_numpy()
    else:
        match=(s[c].fillna("").eq(d[c].fillna(""))).to_numpy()
    column_checks.append(dict(column=c,matching_rows=int(match.sum()),total_rows=len(s)))
    assert match.all()
pd.DataFrame(column_checks).to_csv(out/"source_column_comparison.csv",index=False)
hx=[c for c in d if c.endswith("_Hx")]
nx=[c.replace("_Hx","_Nx") for c in hx]; cols=hx+nx
X=d[cols].to_numpy(float)
assert X.shape==(33121,20) and np.isfinite(X).all() and (X>=0).all()
steps=np.array([v[v>0].min() for v in X.T]); inferred_sf=1/steps
integer_candidates=np.rint(X/steps).astype(np.int64)
residual=np.abs(X/steps-integer_candidates)
all_positive=(integer_candidates>0).all(axis=1)
gm=np.exp(np.log(integer_candidates[all_positive]).mean(axis=1))
estimated_sf=np.median(integer_candidates[all_positive]/gm[:,None],axis=0)
rel=np.abs(inferred_sf/estimated_sf-1)
pd.DataFrame(dict(sample=cols,min_positive=steps,inferred_size_factor=inferred_sf,median_ratio_size_factor=estimated_sf,relative_difference=rel,max_integer_residual=residual.max(axis=0))).to_csv(out/"normalization_factor_audit.csv",index=False)
assert residual.max()<.001 and rel.max()<1e-8
# Descriptive consistency check for reported baseMean.
bm=d.baseMean.to_numpy();mean=X.mean(axis=1)
bad=~np.isclose(mean,bm,rtol=1e-8,atol=1e-8)
screen=(d.padj<.05)&(d.log2FoldChange.abs()>=1)
subsets=[np.array(list(itertools.combinations(range(20),k))) for k in [1,2,3]]
rows=[]
for i in np.flatnonzero(bad):
    trim=np.sort(X[i])[4:16].mean()
    replacements=np.floor(trim*inferred_sf)/inferred_sf
    delta=X[i]-replacements;target=(mean[i]-bm[i])*20
    match=None;matches=0
    for k,ids in enumerate(subsets,1):
        diffs=np.abs(delta[ids].sum(axis=1)-target)
        ok=np.isclose(delta[ids].sum(axis=1),target,rtol=1e-7,atol=1e-5)
        if ok.any():
            j=np.flatnonzero(ok)[0];match=(k,ids[j],diffs[j]);matches=int(ok.sum());break
    rows.append(dict(row_index=int(i),gene=d.gene_symbol_current.iloc[i],reported_baseMean=bm[i],displayed_mean=mean[i],screened=bool(screen.iloc[i]),minimum_replacements=match[0] if match else None,example_candidate_samples=";".join(cols[j] for j in match[1]) if match else "",number_of_matching_minimal_subsets=matches,absolute_sum_residual=match[2] if match else None))
flag=pd.DataFrame(rows);flag.to_csv(out/"base_mean_discrepancies.csv",index=False)
# Candidate replacements are numerical explanations only, not observed Cook's flags.
out_summ=[]
for name,mask in [("all_screened",screen),("exclude_baseMean_discrepancies",screen&~bad),("flagged_screened",screen&bad)]:
    D=np.sign(d[nx].to_numpy()[mask]-d[hx].to_numpy()[mask])
    target=np.sign(d.loc[mask,"log2FoldChange"].to_numpy())[:,None]
    agree=(D==target)
    out_summ.append(dict(group=name,genes=int(mask.sum()),agree=int(agree.sum()),comparisons=agree.size,agreement_fraction=float(agree.mean()),unanimous=int((agree.sum(1)==10).sum())))
pd.DataFrame(out_summ).to_csv(out/"donor_agreement_sensitivity.csv",index=False)
features=None
if len(sys.argv)>4:
    f=pd.read_csv(sys.argv[4]);features=int(f.Gene.isin(d.gene_symbol_current[bad]).sum())
summary=dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),matrix_git_blob=blob,source_rows=len(s),source_columns=len(s.columns),matching_original_cells=len(s)*len(s.columns),all_positive_rows=int(all_positive.sum()),noninteger_measurements=int((np.abs(X-np.rint(X))>1e-8).sum()),max_integer_residual=float(residual.max()),max_relative_size_factor_difference=float(rel.max()),size_factor_range=[float(inferred_sf.min()),float(inferred_sf.max())],baseMean_agree=int((~bad).sum()),baseMean_discrepant=int(bad.sum()),candidate_trimmed_mean_explanations=int(flag.minimum_replacements.notna().sum()),candidate_minimum_replacement_counts={str(k):int(v) for k,v in flag.minimum_replacements.value_counts().items()},screened_affected_genes=flag.loc[flag.screened,"gene"].tolist(),adjusted_p_below_005=int((d.padj<.05).sum()),archived_top5_feature_selections_on_flagged_rows=features,identifier_status={str(k):int(v) for k,v in d.symbol_status.value_counts().items()},directional_sensitivity=out_summ)
(out/"provenance_summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary,indent=2))
