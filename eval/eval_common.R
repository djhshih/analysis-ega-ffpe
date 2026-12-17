#!/usr/bin/env Rscript

# Shared evaluation driver for the FFPE SNV-filter models.
# Per-model scripts provide the dataset and variant-set names explicitly.

project_root <- normalizePath("..", mustWork = TRUE)

source(file.path(project_root, "common-ffpe-snvf", "R", "eval.R"))

model_snvf_ext <- c(
	mobsnvf = "snv",
	vafsnvf = "snv",
	sobdetector = "snv",
	ideafix = "tsv",
	ffpolish = "tsv",
	"gatk-obmm" = "tsv",
	ffperase = "tsv",
	firevat = "tsv",
	fifa = "tsv",
	"gatk-fbob" = "tsv",
	deepsomatic = "tsv",
	ciscall = "tsv"
)

#' Read a ground-truth table, preferring parquet over legacy TSV.
read_ground_truth <- function(ground_truth_dir, sample_name) {
	parquet_path <- file.path(
		ground_truth_dir, sample_name,
		paste0(sample_name, ".ground-truth.parquet")
	)
	tsv_path <- file.path(
		ground_truth_dir, sample_name,
		paste0(sample_name, ".ground-truth.tsv")
	)
	path <- if (file.exists(parquet_path)) parquet_path else tsv_path
	if (!file.exists(path)) {
		stop(sprintf(
			"Ground-truth table not found for %s at %s or %s",
			sample_name, parquet_path, tsv_path
		))
	}
	df <- if (grepl("\\.parquet$", path)) {
		as.data.frame(arrow::read_parquet(path))
	} else {
		arrow::read_delim_arrow(path, delim = "\t")
	}
	df$truth <- as.logical(df$truth)
	df
}

#' Evaluate a set of FFPE tumor samples against matched frozen ground truth.
evaluate_sample_set <- function(
	ffpe_tumoral,
	frozen_tumoral,
	model_name,
	ffpe_snvf_dir,
	ground_truth_dir,
	case_id_col = "tissue_type",
	sample_id_col = "sample_name",
	snvf_ext = "tsv"
) {

	message(sprintf(
		"Evaluating %s | Using FFPE VCFs from: %s, Ground Truths from: %s",
		model_name, ffpe_snvf_dir, ground_truth_dir
	))

	# Skip samples that have no result table for this model, warning loudly.
	# The overall evaluation below therefore uses only completed samples.
	snvf_path_for <- function(sample_name) {
		file.path(ffpe_snvf_dir, model_name, sample_name,
			sprintf("%s.%s.%s", sample_name, model_name, snvf_ext))
	}
	has_snvf <- vapply(ffpe_tumoral[[sample_id_col]], function(s) file.exists(snvf_path_for(s)), logical(1))
	if (any(!has_snvf)) {
		warning(sprintf(
			"Skipping %d/%d %s samples with no result table: %s",
			sum(!has_snvf), length(has_snvf), model_name,
			paste(ffpe_tumoral[[sample_id_col]][!has_snvf], collapse = ", ")
		), call. = FALSE)
		ffpe_tumoral <- ffpe_tumoral[has_snvf, , drop = FALSE]
	}
	if (nrow(ffpe_tumoral) == 0) {
		warning(sprintf(
			"No %s result tables in %s; skipping evaluation",
			model_name, ffpe_snvf_dir
		), call. = FALSE)
		return(invisible(NULL))
	}

	for (i in seq_len(nrow(ffpe_tumoral))) {

		case_id <- as.character(ffpe_tumoral[[case_id_col]][i])
		sample_name <- as.character(ffpe_tumoral[[sample_id_col]][i])
		dataset <- basename(dirname(ffpe_snvf_dir))
		variant_set <- basename(ffpe_snvf_dir)
		outdir_root <- file.path(project_root, "eval", dataset, variant_set)

		message(sprintf("\t%d. Processing Case: %s Sample: %s", i, case_id, sample_name))

		snvf_path <- file.path(
			ffpe_snvf_dir, model_name, sample_name,
			sprintf("%s.%s.%s", sample_name, model_name, snvf_ext)
		)

		if (!file.exists(snvf_path)) {
			message(sprintf("\t\tWarning: %s SNVF does not exist at %s . Skipping", model_name, snvf_path))
			next
		}

		ground_truth <- read_ground_truth(ground_truth_dir, sample_name)

		d <- tryCatch(
			arrow::read_delim_arrow(snvf_path, delim = "\t"),
			error = function(e) {
				# MOBSNVF/VAFSNVF can omit trailing score fields on variants
				# they do not score.  Fill the missing column with NA.
				warning(sprintf(
					"Falling back to read.delim(fill=TRUE) for ragged table: %s",
					snvf_path
				), call. = FALSE)
				read.delim(snvf_path, sep = "\t", check.names = FALSE, fill = TRUE)
			}
		)
		d <- preprocess_filter(d, model_name)
		d <- merge(ground_truth, d, by = c("chrom", "pos", "ref", "alt"))

		if (nrow(d[d$truth, ]) == 0) {
			message(sprintf("\t\tNo true labels exist for %s | Skipping...", snvf_path))
			write_sample_eval(d, NULL, outdir_root, sample_name, model_name)
			next
		}
		if (nrow(d[!d$truth, ]) == 0) {
			message(sprintf("\t\tNo false labels exist for %s | Skipping...", snvf_path))
			write_sample_eval(d, NULL, outdir_root, sample_name, model_name)
			next
		}

		res <- evaluate_filter(d, model_name, sample_name)
		write_sample_eval(d, res, outdir_root, sample_name, model_name)
	}

	# Overall evaluation across all samples
	message("\tPerforming Evaluation across all samples")

	all_score_truth <- do.call(
		rbind,
		lapply(ffpe_tumoral[[sample_id_col]], function(sample_name) {
			path <- file.path(
				outdir_root, "model-scores_truths", sample_name,
				scores_truth_filename(sample_name, model_name)
			)
			d <- read_scores_truth(path)
			if (is.null(d)) {
				warning(sprintf("%s was not found; excluding from overall evaluation", path), call. = FALSE)
				return(NULL)
			}
			d$sample_name <- sample_name
			d
		})
	)

	if (is.null(all_score_truth)) {
		message("\tNo per-sample score/truth tables were available. Skipping overall evaluation.")
		return(invisible(NULL))
	}

	overall_res <- evaluate_filter(all_score_truth, model_name, "all-samples")
	write_overall_eval(all_score_truth, overall_res, outdir_root, "all-samples", model_name)

	colon_score_truth <- all_score_truth[grepl("Colon", all_score_truth$sample_name), ]
	if (nrow(colon_score_truth) > 0) {
		colon_res <- evaluate_filter(colon_score_truth, model_name, "all-colon-samples")
		write_overall_eval(colon_score_truth, colon_res, outdir_root, "all-colon-samples", model_name)
	}

	liver_score_truth <- all_score_truth[grepl("Liver", all_score_truth$sample_name), ]
	if (nrow(liver_score_truth) > 0) {
		liver_res <- evaluate_filter(liver_score_truth, model_name, "all-liver-samples")
		write_overall_eval(liver_score_truth, liver_res, outdir_root, "all-liver-samples", model_name)
	}

	invisible(NULL)
}

#' Read and normalise a sample-annotation table.
#'
#' Annotation tables may label tumours as ``Tumor`` and frozen samples as
#' ``Fresh Frozen``.  Normalise these values to the vocabulary used by the
#' evaluation driver.
read_annot_table <- function(dataset) {
	annot_table <- arrow::read_delim_arrow(file.path(
		project_root, "annot", dataset, "sample_annotations.tsv"
	), delim = "\t")

	if ("sample_type" %in% names(annot_table)) {
		annot_table$sample_type[annot_table$sample_type == "Tumor"] <- "Tumoral"
	}
	if ("preservation" %in% names(annot_table)) {
		annot_table$preservation[annot_table$preservation == "Fresh Frozen"] <- "Frozen"
	}
	annot_table
}

#' Run the standard evaluation for one model.
#'
#' @param model_name Name of the filter/model.
#' @param dataset Dataset identifier, e.g. "EGAD00001004066".
#' @param ffpe_snvf_variant_set Variant-set name under ffpe-snvf/<dataset>.
#' @param ground_truth_variant_set Variant-set name under ground-truth/<dataset>.
#' @param snvf_ext Optional file extension; normally taken from model_snvf_ext.
run_model_eval <- function(
	model_name,
	dataset,
	ffpe_snvf_variant_set,
	ground_truth_variant_set,
	snvf_ext = NULL
) {
	if (is.null(snvf_ext)) {
		snvf_ext <- model_snvf_ext[[model_name]]
	}
	if (is.null(snvf_ext) || is.na(snvf_ext)) {
		stop(sprintf("No SNVF extension configured for model: %s", model_name))
	}

	annot_table <- read_annot_table(dataset)
	annot_table <- annot_table[annot_table$sample_type == "Tumoral", ]
	ffpe_tumoral <- annot_table[annot_table$preservation == "FFPE", ]
	frozen_tumoral <- annot_table[annot_table$preservation == "Frozen", ]
	case_id_col <- if ("tissue_type" %in% names(annot_table)) "tissue_type" else "case_id"

	evaluate_sample_set(
		ffpe_tumoral = ffpe_tumoral,
		frozen_tumoral = frozen_tumoral,
		model_name = model_name,
		ffpe_snvf_dir = file.path(project_root, "ffpe-snvf", dataset, ffpe_snvf_variant_set),
		ground_truth_dir = file.path(project_root, "ground-truth", dataset, ground_truth_variant_set),
		case_id_col = case_id_col,
		snvf_ext = snvf_ext
	)

	invisible(NULL)
}
