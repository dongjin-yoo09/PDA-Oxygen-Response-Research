"""Exploratory sensitivity model from manuscript Appendix A (not an evidence likelihood)."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[1]
scores={
 'EGLN3':[3,3,2,2], 'APLN':[2,3,2,2], 'HIF1A':[2,3,2,2],
 'PTGES':[2,3,0,3], 'BMP4':[2,3,1,1], 'NDUFS2':[1,2,np.nan,2],
}
weights={
 'Baseline':[.25,.10,.20,.30], 'Equal':[.20,.20,.20,.20],
 'Transcriptomic emphasis':[.45,.10,.20,.15],
 'DA-specific emphasis':[.15,.05,.10,.35],
 'External emphasis':[.20,.10,.40,.15],
 'Exclude donor':[.30,0,.25,.30], 'Exclude mechanistic':[.35,.10,.30,0],
}
rows=[]
for scheme,weight in weights.items():
 w=np.array(weight,dtype=float)
 for external_down,ptges_down in product([False,True],repeat=2):
  stats={}
  for gene,original in scores.items():
   x=np.array(original,dtype=float)
   if external_down and x[2]==2:x[2]=1
   if ptges_down and gene=='PTGES':x[3]=2
   # no evidence available for NDUFS2 external context: do not rank
   stats[gene]=float(np.dot(x,w)*100/(3*w.sum())) if np.isfinite(x).all() else np.nan
  ranked=pd.Series(stats).rank(ascending=False,method='min')
  for gene,val in stats.items():
   rows.append({'Scheme':scheme,'External_Downgrade':int(external_down),
                'PTGES_Downgrade':int(ptges_down),'Gene':gene,'Score':val,
                'Rank':ranked[gene]})
out=pd.DataFrame(rows)
(out).to_csv(root/'results/sensitivity_28_effective_configurations_recomputed.csv',index=False)
summary=out.groupby('Gene').agg(Top3=('Rank',lambda x:int((x<=3).sum())),
                                 First=('Rank',lambda x:int((x==1).sum())),
                                 Ranked=('Rank','count'))
summary.to_csv(root/'results/sensitivity_summary_recomputed.csv')
print(summary)
assert summary.loc['EGLN3','Top3']==28
assert summary.loc['APLN','Top3']==28
assert summary.loc['HIF1A','Top3']==28
assert summary.loc['PTGES','Top3']==5
assert summary.loc['BMP4','Top3']==2
assert summary.loc['EGLN3','First']==27
