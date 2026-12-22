# Oxygen-responsive transcriptional programs in human ductus arteriosus smooth muscle cells

**Author:** Dongjin Yoo

This repository supports the manuscript *Oxygen-Responsive Transcriptional Programs in Human Ductus Arteriosus Smooth Muscle Cells: A Secondary Pathway and Donor-Level Analysis*. It contains the corrected working matrix, analysis scripts, retrospective audit outputs and figures. It is not a new human-subjects study or clinical prediction model.

## Sources and reproducibility

Primary expression measurements and differential-expression statistics: Bentley et al. (2021), [Genomics](https://doi.org/10.1016/j.ygeno.2021.07.006); Bentley et al. (2022), [Data in Brief](https://doi.org/10.1016/j.dib.2021.107736); [Mendeley Data v1](https://doi.org/10.17632/z42wpkbb8k.1). Credit the source authors when using these data.

The corrected matrix is `data/processed_human_da_expression.csv.gz` (33,121 rows; original 27 columns plus three identifier-audit columns). It is read directly by Python; no decompression is required. Git blob SHA-1: `df4481ab3f953fe182de00dd3cec68f4f7d60959`; SHA-256: `b8535437505b2399c13b0a236cbd8599182ef5cd8730cce4dd18ecbc2edb3ebf`. The initial snapshot is [ed324c0](https://github.com/dongjin-yoo09/PDA-Oxygen-Response-Research/tree/ed324c080d2ef08c0632caca7598d656e2ed6648).

Install Python 3.11 or newer, preferably the audited Python 3.12 environment, then from the repository root:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p reproduction/day{6,7,8,9,10}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python analysis/reproduce_permutations.py 0 1
```

The smoke test reproduces all 50 selected-feature ranks and the observed classification of all 20 held-out samples. A partial run does not estimate the exact p-value. The scripts below were tested using Python 3.12.16, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, scikit-learn 1.8.0 and matplotlib 3.10.8.

## Reproduce the manuscript analyses

### Donor consistency and classifier sensitivity

```bash
python audits/day6/reproduce_donor_consistency.py data/processed_human_da_expression.csv.gz reproduction/day6
python audits/day7/reproduce_classifier_sensitivity.py data/processed_human_da_expression.csv.gz data/original_feature_selections.csv reproduction/day7
```

Expected: 309 screened genes (126 normoxia-higher, 183 hypoxia-higher), 2,897/3,090 directional agreements (93.75%), 168 unanimous genes. The selected panel includes one exploratory non-screened gene. The classifier grid has 30 settings (19 with 100%, 6 with 95% and 5 with 80% balanced accuracy); baseline feature selection and scaling occur only inside training folds.

### Exact within-donor permutation test

```bash
python audits/day8/reconcile_permutation_assignments.py data/processed_human_da_expression.csv.gz data/original_permutation_assignments.csv results/permutation_results.csv reproduction/day8
python audits/day8/verify_permutation_reimplementation.py data/processed_human_da_expression.csv.gz reproduction/day8/assignment_crosswalk.csv reproduction/day8 6
```

The second command uses Linux multiprocessing fork (six workers; use one for a smaller footprint). The historical numerical assignment IDs originally matched 154/1,024 values before alignment. One inferred donor-order mapping reconciles every assignment; a fresh exhaustive run independently reproduces all 1,024 accuracies. Four assignments reach the observed balanced accuracy of 1.00, giving p = 4/1,024 = 0.00390625. This is not recovery of the historical execution environment. The older `analysis/reproduce_permutations.py 0 1024` reports the pre-alignment ID comparison for historical continuity; use the audit commands for donor-aligned verification.

### Dataset provenance and normalization

```bash
python audits/day9/fold_normalization_sensitivity.py data/processed_human_da_expression.csv.gz data/original_feature_selections.csv reproduction/day9/fold_normalization_sensitivity.csv
# Obtain the original Data_in_brief.csv from the Mendeley deposit; check the SHA-256 before running.
python audits/day9/audit_dataset_provenance.py data/processed_human_da_expression.csv.gz /path/to/Data_in_brief.csv reproduction/day9 data/original_feature_selections.csv
```

The preserved comparison copy matched 894,267 original matrix cells, SHA-256 `05a8ec6653ac8171c6a9a61743c1a72671cff7c0412a5f3ae95f2524522982d1`. It was not a fresh direct download from Mendeley. Size-factor and integer-count reconstruction are consistent with DESeq2-style normalization; 201 baseMean differences admit candidate trimmed-mean replacement explanations. Actual raw counts, Cook's-distance flags and original differential-expression model were not independently authenticated. The archived adjusted-significant row count of 1,485 differs from 1,344 in the original paper; the reason remains unresolved. The stronger 309-gene screen is reproducible. Training-reference normalization sensitivity gives 20/20 classifications (44/50 matching feature ranks); no new exact permutation p-value is claimed.

### Gene Ontology and STRING

```bash
python audits/pathway/verify_go_archive.py data/go_enrichment_results.csv data/go_enrichment_metadata.json reproduction/pathway
```

The historical archive has 71 significant rows (34 normoxia, 37 hypoxia). Do not use its historical `Contributing_Genes` column: 64/71 rows contain failed identifiers. A fresh g:Profiler API rerun using the same archived queries and database version returned 336 significant term-group rows (153 normoxia, 183 hypoxia); all 71 historical terms remained significant and their query, term and intersection sizes matched, but only 3 adjusted p-values agreed within 2% relative tolerance. Use the [verified results](audits/day13_go/verified_go_results.csv), [comparison](audits/day13_go/archived_vs_rerun.csv), [full response archive and reproduction instructions](audits/day13_go/README.md), and [updated Figure 2](figures/figure2_verified.png). Historical results are retained for transparency; the fresh API response supplies the current manuscript's p-values and contributor IDs. The original STRING edge table has now been recovered (76 directed rows, 38 unique pairs, 18 represented proteins). STRING 12.5 reproduces all 38 pairs, combined scores and seven comparable evidence channels exactly; both 12.0 and 12.5 reproduce the same 27 high-confidence pairs among 12 proteins. See [the audit and reproduction instructions](audits/day14_string/README.md), [verified edges](audits/day14_string/verified_high_confidence_edges.csv) and [version comparison](audits/day14_string/verification_summary.csv). The rerun is restricted to the 18 protein IDs observed in the edge export; a potentially isolated nineteenth node and the exact original query settings cannot be authenticated.

### External comparison

```bash
python audits/day10/verify_external.py data/processed_human_da_expression.csv.gz --out reproduction/day10
```

External source: [GSE154427](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154427) and [Moreau et al. (2021)](https://doi.org/10.1161/ATVBAHA.121.315579). The original public RNA-seq RPKM matrix and GEO sample metadata have been retrieved; all six columns and four RefSeq transcript rows match the source. Independent extraction, Welch tests and four-test BH correction reproduced all 28 archived numeric values to within 1e-10. No external transcript passes adjusted p < .05. See [source provenance and reproduction instructions](audits/day15_external/README.md), [six-sample extract](audits/day15_external/sample_rpkm.csv), [verified statistics](audits/day15_external/verified_external_results.csv) and [comparison](audits/day15_external/archived_vs_verified.csv). [Figure 4](figures/figure4_audited_external.png) is numerically unchanged. This is an exploratory cross-context comparison, not independent biological or predictive validation.

### Outputs and historical exploratory work

- `audits/day6` through `audits/day10`: reproducibility scripts, saved verification results and README files, including the full donor-aligned assignment crosswalk.
- `audits/pathway`: GO term-level export and documented membership issues.
- `figures/`: Figures 2, 3 and updated Figure 4.
- `docs/`: historical December 2026 manuscript review snapshots, **not the current submission manuscript**.
- `analysis/recompute_sensitivity.py` and `results/sensitivity_*.csv`: earlier exploratory evidence-ranking sensitivity (28 effective settings); excluded from the submitted study. Scores are not probabilities.
- `data/`: pinned historical input files; `results/`: original saved classifier and exploratory outputs.

## Manuscript access

The editorial master is maintained separately in Google Docs. Reviewers should receive the current manuscript through the journal submission system; the public repository is the reproducibility supplement. Earlier public copies are historical and may differ from the submitted version.

## Limitations and reuse

This study reuses previously published molecular data from ten donor-derived cell lines, not new human subjects or independently recruited validation cases. Oxygen-associated expression does not establish ductal closure mechanisms, treatment efficacy or clinical utility. The repository is publicly viewable. No code or derived-data license has been granted by the author; original source data and third-party resources remain subject to their own reuse terms. No repository DOI has been assigned.
