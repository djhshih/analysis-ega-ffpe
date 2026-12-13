#!/usr/bin/env Rscript
source("eval_common.R")

# EGAD50000001950: orientation and alignment branches share the orientation
# ground truth.
egad50000001950_variant_sets <- c(
	"filtered_pass-orientation-exome",
	"filtered_pass-orientation-exome-blacklist",
	"filtered_pass-orientation-exome-blacklist-micr1234",
	"filtered_pass-alignment-exome",
	"filtered_pass-alignment-exome-blacklist",
	"filtered_pass-alignment-exome-blacklist-micr1234"
)

for (variant_set in egad50000001950_variant_sets) {
	run_model_eval(
		model_name = "deepsomatic",
		dataset = "EGAD50000001950",
		ffpe_snvf_variant_set = variant_set,
		ground_truth_variant_set = "filtered_pass-orientation-exome"
	)
}

# EGAD00001004066: exome, blacklist, and MicroSEC-cleaned branches. The
# MicroSEC-cleaned branch is evaluated against the blacklist ground truth.
egad00001004066_variant_sets <- c(
	"somatic_filtered-exome",
	"somatic_filtered-exome-blacklist",
	"somatic_filtered-exome-blacklist-micr1234"
)

for (variant_set in egad00001004066_variant_sets) {
	ground_truth_variant_set <- if (variant_set == "somatic_filtered-exome-blacklist-micr1234") {
		"somatic_filtered-exome-blacklist"
	} else {
		variant_set
	}
	run_model_eval(
		model_name = "deepsomatic",
		dataset = "EGAD00001004066",
		ffpe_snvf_variant_set = variant_set,
		ground_truth_variant_set = ground_truth_variant_set
	)
}
