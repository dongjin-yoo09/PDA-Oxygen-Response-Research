Day 9: dataset provenance and normalization audit
Published data DOI: https://doi.org/10.17632/z42wpkbb8k.1
Data article: https://doi.org/10.1016/j.dib.2021.107736
Main research article: https://doi.org/10.1016/j.ygeno.2021.07.006
DESeq2 methods: https://doi.org/10.1186/s13059-014-0550-8
DESeq2 reference: https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html
Pinned archived matrix and original_feature_selections.csv: https://github.com/dongjin-yoo09/PDA-Oxygen-Response-Research/tree/ed324c080d2ef08c0632caca7598d656e2ed6648/data
The original-column comparison used the preserved source copy Data_in_brief.csv (SHA-256 recorded in provenance_summary.json); not a fresh direct download from Mendeley.
Run:
python audit_dataset_provenance.py processed_human_da_expression.csv.gz Data_in_brief.csv out original_feature_selections.csv
python fold_normalization_sensitivity.py processed_human_da_expression.csv.gz original_feature_selections.csv out/fold_normalization_sensitivity.csv
Candidate integer counts were reconstructed from the minimum positive value of each sample column and checked against DESeq2's median-ratio estimator. This does not authenticate original HTSeq counts. The baseMean check uses rtol=1e-8, atol=1e-8. The 201 discrepancies each admit a numerical explanation via one to three 20%-trimmed-mean candidate replacements (integer truncation), with rtol=1e-7 and atol=1e-5 on summed differences. Candidate samples are not verified Cook's-distance outliers. No primary statistics or expression values were modified. The preserved source contains 1485 adjusted-significant rows while the main article reports 1344; the cause remains unverified. The fold-normalization sensitivity is observed-label only; no new permutation p-value or external validation is implied.
