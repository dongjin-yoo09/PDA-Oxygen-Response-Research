# Archived GO results: membership integrity audit

The deposited g:Profiler results contain 71 significant term-level rows (34 normoxia-higher and 37 hypoxia-higher). The saved query and result metadata support the version and settings reported in the paper. This audit checks the export against the metadata; it does not rerun the original enrichment.

The historical `Contributing_Genes` column is inconsistent with the response metadata: 33/34 normoxia and 31/37 hypoxia terms list at least one identifier that the metadata reports failed mapping. Matching reported list lengths to intersection sizes does not authenticate membership identity. The remaining seven rows are not independently authenticated either. Do not use any historical term membership list as evidence. The raw response with aligned intersection evidence is not included in the retrieved packages. `membership_mapping_flags.csv` documents this issue without guessing corrected memberships.

Use `go_term_level_archive.csv`, which preserves all term IDs, names, adjusted p-values, and reported size fields from the saved export while omitting the unreliable contributor lists. The original CSV is retained as a historical record; archived adjusted p-values and intersection sizes have not been independently refit.

Run from the root:
```
python audits/pathway/verify_go_archive.py data/go_enrichment_results.csv data/go_enrichment_metadata.json reproduction/pathway
```

STRING: the manuscript's historical protein-association summary does not have a corresponding source edge export in the public repository. Neither the historical database release nor individual edges are independently reproducible from this snapshot. Treat the STRING component as contextual and provisional until the saved export or a clearly labeled new query is available.
