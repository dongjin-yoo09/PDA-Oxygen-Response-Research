"""Rerun the four historical tests when the GEO RPKM matrix and exact column labels are available."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from verify_external import bh

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("matrix",help="GEO RNA-seq RPKM .txt or .txt.gz")
p.add_argument("--transcript-column",required=True,help="Exact matrix column containing RefSeq IDs")
p.add_argument("--control",nargs=3,required=True,help="Exact column names corresponding to GSM4058570–72")
p.add_argument("--hypoxia",nargs=3,required=True,help="Exact column names corresponding to GSM4058573–75")
p.add_argument("--archive",default=str(Path(__file__).with_name("archived_external_transcript_comparison.csv")))
p.add_argument("--out",required=True)
a=p.parse_args()
cols=a.control+a.hypoxia
if len(set(cols))!=6 or a.transcript_column in cols:
    raise ValueError("Six unique sample columns and a separate transcript column are required")
m=pd.read_csv(a.matrix,sep="\t",compression="infer",low_memory=False)
arch=pd.read_csv(a.archive)
rows=[]
for row in arch.itertuples():
    # Permit versioned accessions without collapsing duplicate rows.
    hit=m.loc[m[a.transcript_column].astype(str).str.replace(r"\.\d+$","",regex=True)==row.Transcript]
    if len(hit)!=1:
        raise ValueError(f"{row.Transcript}: expected one source row, found {len(hit)}")
    values=hit[cols].iloc[0].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values<0).any():
        raise ValueError(f"{row.Transcript}: invalid RPKM")
    control,hypoxia=values[:3],values[3:]
    cm,hm=control.mean(),hypoxia.mean()
    if cm<=0 or hm<=0:
        raise ValueError(f"{row.Transcript}: no finite log ratio without a pseudocount")
    stat,pvalue=ttest_ind(hypoxia,control,equal_var=False)
    if not np.isfinite([stat,pvalue]).all(): raise ValueError("Nonfinite Welch statistic")
    rows.append({"Gene":row.Gene,"Transcript":row.Transcript,**dict(zip(cols,values)),
                 "Control_Mean":cm,"Hypoxia_Mean":hm,"Mean_Difference":hm-cm,
                 "Log2FC":np.log2(hm/cm),"Welch_t_statistic":stat,"P_value":pvalue})
res=pd.DataFrame(rows)
res["Adjusted_P_value"]=bh(res.P_value)
for col in ["Control_Mean","Hypoxia_Mean","Mean_Difference","Log2FC","Welch_t_statistic","P_value","Adjusted_P_value"]:
    res[f"{col}_matches_archive"]=np.isclose(res[col],arch[col],atol=1e-8,rtol=1e-8)
res.to_csv(a.out,index=False)
print(res[["Gene","Log2FC","P_value","Adjusted_P_value"]].to_string(index=False))
