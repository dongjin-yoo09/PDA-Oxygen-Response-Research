Day 7: observed-label classifier parameter sensitivity
Sources at pinned repository commit ed324c080d2ef08c0632caca7598d656e2ed6648:
https://github.com/dongjin-yoo09/PDA-Oxygen-Response-Research/tree/ed324c080d2ef08c0632caca7598d656e2ed6648/data
Download processed_human_da_expression.csv.gz and original_feature_selections.csv.
Run:
python reproduce_classifier_sensitivity.py processed_human_da_expression.csv.gz original_feature_selections.csv output_dir
Environment versions recorded in environment.json. Grid defined before running this audit: k=1,3,5,10,20,50 and C=0.01,0.1,1,10,100. All configurations are reported; original k=5 C=0.1 is retained. Each of ten donor-held-out folds selects features and fits scaling on training data only. The observed-label grid is retrospective and shares donors across settings; it is not external validation or a selection-adjusted test. No new permutation test performed. Original permutation p-value applies only to original configuration.
