Day 8: permutation-assignment reconciliation
Pinned source commit ed324c080d2ef08c0632caca7598d656e2ed6648:
https://github.com/dongjin-yoo09/PDA-Oxygen-Response-Research/tree/ed324c080d2ef08c0632caca7598d656e2ed6648
Download data/processed_human_da_expression.csv.gz, data/original_permutation_assignments.csv and results/permutation_results.csv.
Run:
python reconcile_permutation_assignments.py processed_human_da_expression.csv.gz original_permutation_assignments.csv permutation_results.csv out
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify_permutation_reimplementation.py processed_human_da_expression.csv.gz out/assignment_crosswalk.csv out 6
The second script uses Linux multiprocessing fork; set workers to 1 for a smaller computation footprint. The fresh run used scikit-learn 1.8.0. Both scripts compare integer correct classification counts out of 20 (balanced labels). The first searches all possible one-to-one orderings using necessary singleton and paired-assignment constraints; the unique full match corresponds to lexicographic donor order. This is an inferred historical mapping, not recovery of the original code. All 1024 stored and independently recomputed assignment accuracies agree after alignment. The exact tail probability remains 4/1024 = 0.00390625.
