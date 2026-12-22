# External transcript comparison verification (Day 15, 2026-12-22)

The four retrospectively selected transcripts in the manuscript were re-extracted independently from the original public RNA-seq RPKM matrix of GEO GSE154427 (Moreau et al., 2021). No additional transcripts or groups were selected.

Source series: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154427
Primary publication: https://doi.org/10.1161/ATVBAHA.121.315579
Matrix: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154427/suppl/GSE154427_RNA-Seq_HAEC_HUVEC_HASMC_Macrophages_RPKM.txt.gz
SHA-256 (compressed): 7f8d9f9bdd74bd769c87406276fcf62628ead3670c195c5f4b36e699847e9f94
Metadata: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154427/soft/GSE154427_family.soft.gz
SHA-256 (compressed): 34470eb2ae34ec1cf83ad7b595a64e1049d2ec9b47d8a550106c450c1c5cc109

The six matrix columns exactly match the GEO sample titles: HASMC.RNA.control.rep1–3 (GSM4058570–GSM4058572) and HASMC.RNA.hypoxia_7h.rep1–3 (GSM4058573–GSM4058575), all RNA-seq human aortic smooth muscle cells, with the hypoxia group exposed to 1% O2 for seven hours. The unique RefSeq accessions and gene annotations were checked in the source matrix. Only those six samples and four transcript rows were extracted. The full original source files are referenced by URL and SHA-256 rather than redistributed; the limited derived extract is included for reproduction with attribution.

For each transcript, log2FC = log2(hypoxia mean/control mean); the two-sided Welch independent-groups t-test is applied to the untransformed RPKM values (hypoxia first) and the four raw p-values are adjusted together using Benjamini–Hochberg. All 28 numeric comparisons (two means, difference, log2FC, t, raw p, adjusted p for each of four transcripts) agree with the saved archived summary within 1e-10; maximum absolute difference 1.11e-16. All directions and significance flags are unchanged. APLN raw p=0.0346183, minimum adjusted p=0.1352574, and zero of four adjusted p-values are below 0.05.

Reproduction: Python with numpy and scipy (verified with numpy 2.3.5 / scipy 1.17.0).
- `python reproduce_external.py`: regenerate results from the saved sample extract.
- `python reproduce_external.py --download`: also download and SHA-256 check the two public source files if missing, independently verify metadata and re-extract sample values. Run in a writable copy; generated CSVs are overwritten.

Interpretation: this verifies numerical reproducibility, not the underlying statistical independence of replicates, the appropriateness of RPKM for genome-wide inference, or biological replication of PDA. The groups contain three samples each, and no donor pairing is assumed. The four retrospectively selected transcripts and four-test FDR correction are exploratory; the different cell type, oxygen level and duration limit cross-context inference. No claim of clinical or mechanistic validation is warranted.
