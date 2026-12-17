#!/usr/bin/env Rscript
source("eval_common.R")

# MicroSEC is run once on the base orientation set.  The downstream
# blacklist/alignment branches are subsets, so the base score table is the
# appropriate evaluation unit for the MicroSEC model itself.
run_model_eval(
	model_name = "microsec",
	dataset = "EGAD50000001950",
	ffpe_snvf_variant_set = "filtered_pass-orientation-exome",
	ground_truth_variant_set = "filtered_pass-orientation-exome"
)

# Previous EGA dataset calls (kept for reference; do not run):
# run_model_eval(
# 	model_name = "microsec",
# 	dataset = "EGAD00001004066",
# 	ffpe_snvf_variant_set = "somatic_filtered-exome",
# 	ground_truth_variant_set = "somatic_filtered-exome"
# )
