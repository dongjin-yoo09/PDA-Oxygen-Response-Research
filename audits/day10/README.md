# Day 10 external comparison audit

The manuscript's previously reported external comparison is exploratory and is not a validation of ductus arteriosus closure or the classifier.

## Source and scope
- GEO series: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154427
- RNA-seq supplementary matrix listed in GEO: GSE154427_RNA-Seq_HAEC_HUVEC_HASMC_Macrophages_RPKM.txt.gz
- NCBI supplementary URL: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154427/suppl/GSE154427_RNA-Seq_HAEC_HUVEC_HASMC_Macrophages_RPKM.txt.gz
- Series lists HASMC.RNA.control.rep1–3, GSM4058570–GSM4058572, and HASMC.RNA.hypoxia_7h.rep1–3, GSM4058573–GSM4058575; hypoxia is 1% oxygen for seven hours. There are other sequencing assays and treatment groups in this series, which must not be substituted.
- Primary study: Moreau et al., 2021; https://doi.org/10.1161/ATVBAHA.121.315579
- The historical summary CSV was retrieved from the public GitHub repo dongjin-yoo09/PDA-Oxygen-Response-Research, pinned commit ed324c080d2ef08c0632caca7598d656e2ed6648, path data/external_transcript_comparison.csv, blob c7d3691efd2139fa5c28aa857a7666d263fa5c1d. The primary data are the 33,121-row pinned matrix data/processed_human_da_expression.csv.gz (blob df4481ab3f953fe182de00dd3cec68f4f7d60959).

## Verified
- RefSeq gene associations: EGLN3 NM_022073, APLN NM_017413, HIF1A NM_181054, PTGES NM_004878. Version suffixes in historical data are unknown.
- All group mean differences and log2 ratios reproduced to numerical precision.
- Benjamini–Hochberg across the four archived raw p-values reproduced all four adjusted p-values. APLN alone has unadjusted p<0.05, but no adjusted p<0.05. Smallest q=0.135257356614125.
- All four archived t/p pairs are consistent with a two-sided Welch t distribution having 2–4 degrees of freedom, as expected for two groups of three. The implied degrees of freedom are diagnostics inferred from the archive, not independent estimates or recomputed tests.
- Three sign matches after inversion of the primary normoxia/hypoxia contrast. PTGES has a negligible external effect of -0.07394 log2FC.
- New Figure 4 uses only the four audited rows. The prior figure's other transcript entries have no saved statistical summaries; the prior figure remains in the historical manuscript snapshot and is not the submission figure.

## Unverified
A fresh GEO matrix download was not obtainable in this environment, and the historical per-replicate values and exact column labels were not found in the relevant saved packages. The four Welch tests and historical source extraction cannot yet be independently rerun. No raw values were fabricated, no new significance tests from inferred values were performed, and no external validation claim is made. Replicate pairing, donor identity, sample-level QC, and selection of transcripts remain unverified. Adjustment covers only the retrospective four-transcript panel rather than a transcriptome-wide family.

## Reproduce
Install numpy, pandas, scipy, matplotlib. From this directory:
```
python verify_external.py /path/to/processed_human_da_expression.csv.gz --out audit_output
```
This generates the verification CSV and Figure 4 from archived summary values. Once the original GEO RPKM matrix is recovered, inspect the actual column names, verify them against the six accessions, then use the separate raw rerun script:
```
python rerun_from_rpkm.py /path/to/GSE154427_RNA-Seq_HAEC_HUVEC_HASMC_Macrophages_RPKM.txt.gz --transcript-column ACTUAL_REFSEQ_COLUMN --control ACTUAL_C1 ACTUAL_C2 ACTUAL_C3 --hypoxia ACTUAL_H1 ACTUAL_H2 ACTUAL_H3 --out raw_reproduction.csv
```
The second script requires exact column names and refuses ambiguous or missing transcripts; it has not been executed against the GEO matrix. It compares the raw rerun to the archive. Do not interpret either script as an external classifier validation. GitHub publication is reserved for Day 11.
