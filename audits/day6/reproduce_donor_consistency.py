"""Reproduce descriptive donor agreement from the pinned archived processed matrix.
Usage: python reproduce_donor_consistency.py path/to/processed_human_da_expression.csv.gz [output_dir]
Uses Python standard library only. No refitting of expression statistics.
"""
import csv, gzip, hashlib, math, sys
from pathlib import Path
from collections import Counter
source = Path(sys.argv[1])
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("donor_consistency")
out.mkdir(parents=True, exist_ok=True)
raw = source.read_bytes()
blob = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
assert blob == "df4481ab3f953fe182de00dd3cec68f4f7d60959", f"Unexpected Git blob hash: {blob}"
with gzip.open(source, "rt", newline="") as f:
    reader = csv.DictReader(f)
    donors = [c[:-3] for c in reader.fieldnames if c.endswith("_Hx")]
    rows = list(reader)
assert len(rows) == 33121 and len(donors) == 10
def number(v):
    return float(v) if v else math.nan
def evaluate(r):
    lfc = number(r["log2FoldChange"])
    fdr = number(r["padj"])
    direction = 1 if lfc > 0 else -1
    signs = []
    for d in donors:
        h, n = number(r[d+"_Hx"]), number(r[d+"_Nx"])
        assert math.isfinite(h) and math.isfinite(n) and min(h,n) >= 0
        delta = n-h
        signs.append("agree" if delta*direction > 0 else "opposite" if delta*direction < 0 else "tie")
    c = Counter(signs)
    return dict(gene=r["gene_symbol_current"],source_symbol=r["source_symbol"],
                log2FoldChange=lfc,padj=fdr,reference_direction="normoxia" if direction==1 else "hypoxia",
                agree=c["agree"],opposite=c["opposite"],tie=c["tie"],
                **dict(zip(donors, signs)))
screened = [r for r in rows if number(r["padj"]) < .05 and abs(number(r["log2FoldChange"])) >= 1]
assert len(screened)==len({r["source_symbol"] for r in screened})==len({r["gene_symbol_current"] for r in screened})==309
results=[evaluate(r) for r in screened]
selected=[evaluate(r) for r in rows if r["gene_symbol_current"] in {"EGLN3","APLN","HIF1A","PTGES","BMP4","NDUFS2"}]
assert len(selected)==6 and sum(r["agree"] for r in selected)==58
def write(name, data):
    with (out/name).open("w", newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader();w.writerows(data)
write("screened_gene_agreement.csv",results)
write("selected_gene_agreement.csv",selected)
summary=[]
distribution=[]
for label, group in [("all",results),("normoxia",[r for r in results if r["reference_direction"]=="normoxia"]),("hypoxia",[r for r in results if r["reference_direction"]=="hypoxia"])]:
    n=len(group)
    agree=sum(r["agree"] for r in group)
    summary.append(dict(group=label,genes=n,gene_donor_comparisons=n*10,agree=agree,opposite=sum(r["opposite"] for r in group),tie=sum(r["tie"] for r in group),agreement_fraction=agree/(n*10),unanimous=sum(r["agree"]==10 for r in group),at_least_9=sum(r["agree"]>=9 for r in group),at_least_8=sum(r["agree"]>=8 for r in group)))
    for k in range(11):
        distribution.append(dict(group=label,agreeing_donors=k,genes=sum(r["agree"]==k for r in group)))
write("summary.csv",summary)
write("distribution.csv",distribution)
write("donor_summary.csv",[dict(donor=d,genes=len(results),agree=sum(r[d]=="agree" for r in results),opposite=sum(r[d]=="opposite" for r in results),tie=sum(r[d]=="tie" for r in results)) for d in donors])
print(*summary,sep="\n")
