Day 6: descriptive donor-level directional agreement
Source: https://github.com/dongjin-yoo09/PDA-Oxygen-Response-Research/blob/ed324c080d2ef08c0632caca7598d656e2ed6648/data/processed_human_da_expression.csv.gz
Git blob SHA-1: df4481ab3f953fe182de00dd3cec68f4f7d60959
Download the pinned matrix and run:
python reproduce_donor_consistency.py path/to/processed_human_da_expression.csv.gz output_dir
This is a secondary analysis of archived processed measurements; no re-normalization or refitting. A match means the sign of normoxia minus hypoxia agrees with the reported log2 fold change. Exact ties are recorded separately and retained in denominators. Results from all screened rows are descriptive, not independent validation. NDUFS2 is only in the exploratory selected panel, not the 309-gene set.
