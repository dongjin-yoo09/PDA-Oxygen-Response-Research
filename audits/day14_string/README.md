# STRING network verification (Day 14)

## Recovered source
The author's original Google Sheets workbook named STRING, tab string_interactions_19_nodes, last modified 2026-11-23 UTC, contains 76 data rows. The unformatted cell values were exported as archived_string.tsv (no score changes). Each undirected pair appeared twice, once per orientation, with identical scores including the homology column. No self-pairs or repeated directed pairs occurred. The table contains 38 unique pairs among 18 human STRING protein IDs. The tab name suggests 19 nodes, but an edge table cannot identify a potentially isolated nineteenth node, and the original query list/settings are not independently established. The rerun is deliberately limited to the 18 IDs observed in the recovered table; it does not claim completeness for an unseen node.

## Independent API retrieval
On 2026-12-22 UTC the same 18 stable protein IDs were queried at https://version-12-0.string-db.org and https://version-12-5.string-db.org using the network API. Both queries used species=9606, network_type=functional, required_score=400 and add_nodes=0 (no expansion). The version endpoints confirm the releases; the request parameters and full unmodified TSV network responses are retained. The 400 threshold matches the scope of the recovered rows (minimum combined score 0.411); the analysis threshold is 0.900. The original threshold is inferred rather than documented. API details: https://version-12-0.string-db.org/help/api/.

## Findings
- Archived: 38 unique pairs; 27 with combined score >=0.900, involving 12 proteins.
- STRING 12.5: all 38 archived pairs retained and no additional pairs among the queried IDs at threshold 400. All 38 combined scores and all seven common evidence-channel scores match exactly (as returned). The API does not expose a separate homology column; this column was checked only for archived reciprocal agreement.
- STRING 12.0: 39 pairs at threshold 400, 37 shared with the archive. At threshold 900, the same 27 high-confidence pairs are retained; 21 of their combined scores match exactly. This sensitivity check supports the high-confidence topology, but 12.5 reproduces the archived numerical results more closely. An exact historical version cannot be proven solely from score agreement.
- High-confidence components in 12.5: seven Complex I proteins with 21 edges and five HIF-associated proteins with six edges. This is a selected protein panel, not a measured ductus-specific interaction network, a genome-wide network enrichment test or evidence of direct binding or causal regulation.

## Reproduction
Run `python reproduce_string.py` (Python standard library only) to regenerate comparison and summary CSVs from the archived and saved API TSVs. Run `python reproduce_string.py --live` in a copy of this folder to retrieve new responses from the fixed version endpoints. This overwrites the response TSVs in that copy. No new gene/protein selection was performed to maximize score agreement.

## Data source and reuse
STRING protein association scores (recovered historical tab and version 12.0/12.5 API responses) are credited to STRING, https://string-db.org/; data are distributed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/; https://string-db.org/cgi/access?footer_active_subpage=licensing). The recovered TSV is a format conversion; derived CSVs deduplicate, filter and compare STRING rows. This attribution applies to STRING data, not the user's original code, manuscript or other third-party sources; their permissions are unchanged.

Szklarczyk et al. (2023), Nucleic Acids Research 51(D1), D638–D646, https://doi.org/10.1093/nar/gkac1000.
Szklarczyk et al. (2025), Nucleic Acids Research 53(D1), D730–D737, https://doi.org/10.1093/nar/gkae1113.
