#!/usr/bin/env Rscript
source("eval_common.R")

args <- commandArgs(trailingOnly = TRUE)
run_dataset <- function(dataset) {
	if (dataset == "EGAD50000001950") {
		# EGAD50000001950: orientation and alignment branches share the
		# orientation ground truth.
		variant_sets <- c(
			"filtered_pass-orientation-exome",
			"filtered_pass-orientation-exome-blacklist",
			"filtered_pass-orientation-exome-blacklist-micr1234",
			"filtered_pass-alignment-exome",
			"filtered_pass-alignment-exome-blacklist",
			"filtered_pass-alignment-exome-blacklist-micr1234"
		)
		gt <- "filtered_pass-orientation-exome"
	} else if (dataset == "EGAD00001004066") {
		# EGAD00001004066: exome, blacklist, and MicroSEC-cleaned branches all
		# reuse the exome ground truth.
		variant_sets <- c(
			"somatic_filtered-exome",
			"somatic_filtered-exome-blacklist",
			"somatic_filtered-exome-blacklist-micr1234"
		)
		gt <- "somatic_filtered-exome"
	} else {
		stop("Unknown dataset: ", dataset)
	}
	for (variant_set in variant_sets) {
		run_model_eval(
			model_name = "ciscall",
			dataset = dataset,
			ffpe_snvf_variant_set = variant_set,
			ground_truth_variant_set = gt
		)
	}
}

if (length(args) > 0) {
	for (dataset in args) run_dataset(dataset)
} else {
	run_dataset("EGAD50000001950")
	run_dataset("EGAD00001004066")
}
