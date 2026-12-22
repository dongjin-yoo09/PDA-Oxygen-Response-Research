"""Verify archived GSE154427 summary and regenerate Figure 4; not a raw-sample rerun."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.optimize import brentq
import matplotlib.pyplot as plt

def bh(p):
    p=np.asarray(p,dtype=float)
    order=np.argsort(p)
    adjusted=np.empty(len(p))
    adjusted[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return adjusted

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary",help="Pinned corrected primary CSV or CSV.gz")
    parser.add_argument("--archive",default=str(Path(__file__).with_name("archived_external_transcript_comparison.csv")))
    parser.add_argument("--out",default=str(Path(__file__).parent))
    a=parser.parse_args()
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    e=pd.read_csv(a.archive).set_index("Gene").loc[["EGLN3","APLN","HIF1A","PTGES"]].reset_index()
    p=pd.read_csv(a.primary)
    assert not e.Gene.duplicated().any()
    primary=p[p.hgnc_symbol.isin(e.Gene)].set_index("hgnc_symbol")
    assert len(primary)==4 and primary.index.is_unique
    e["primary_hypoxia_vs_normoxia_log2FC"]=-e.Gene.map(primary.log2FoldChange)
    e["recomputed_external_log2FC"]=np.log2(e.Hypoxia_Mean/e.Control_Mean)
    e["recomputed_BH"]=bh(e.P_value)
    e["implied_Welch_df"]=[brentq(lambda df: 2*t.sf(abs(s),df)-pv,2,4) for s,pv in zip(e.Welch_t_statistic,e.P_value)]
    e["direction_matches_numeric"]=np.sign(e.primary_hypoxia_vs_normoxia_log2FC)==np.sign(e.recomputed_external_log2FC)
    assert np.allclose(e.Log2FC,e.recomputed_external_log2FC,atol=1e-12,rtol=1e-12)
    assert np.allclose(e.Adjusted_P_value,e.recomputed_BH,atol=1e-12,rtol=1e-12)
    assert np.allclose(e.Mean_Difference,e.Hypoxia_Mean-e.Control_Mean,atol=1e-12,rtol=1e-12)
    assert (e.Significant_Adjusted==(e.recomputed_BH<0.05)).all()
    assert (e.Significant_Raw==(e.P_value<0.05)).all()
    e.to_csv(out/"external_summary_verification.csv",index=False)
    fig,ax=plt.subplots(figsize=(7.5,3.5),dpi=240)
    x=np.arange(len(e)); width=.33
    ax.bar(x-width/2,e.primary_hypoxia_vs_normoxia_log2FC,width,color="#2d6c9c",label="DA: hypoxia / normoxia")
    ax.bar(x+width/2,e.recomputed_external_log2FC,width,color="#d68131",label="Aortic SMC: hypoxia / control")
    ax.axhline(0,color="#555",linewidth=.8)
    ax.set_xticks(x,e.Gene)
    ax.set_ylabel("log₂ fold change")
    ax.set_ylim(-2.15,4.4)
    ax.spines[["top","right"]].set_visible(False)
    ax.yaxis.grid(True,alpha=.18); ax.set_axisbelow(True)
    ax.legend(loc="upper right",frameon=False,fontsize=9)
    for c in ax.containers:
        ax.bar_label(c,labels=[f"{v:+.2f}" for v in c.datavalues],fontsize=8,padding=3)
    fig.tight_layout()
    fig.savefig(out/"figure4_audited_external.png",dpi=240)
    plt.close(fig)
    print(e[["Gene","primary_hypoxia_vs_normoxia_log2FC","recomputed_external_log2FC","P_value","recomputed_BH","implied_Welch_df","direction_matches_numeric"]].to_string(index=False))
if __name__=="__main__": main()
