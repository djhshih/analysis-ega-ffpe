## This script is used to make ROC and PRC plots from the evaluation results aggregated using combine_results.R
source("../common-ffpe-snvf/R/plot.R")
source("../common-ffpe-snvf/R/eval.R")

dset_dirs <- c(
	"EGAD50000001950/filtered_pass-orientation-exome-blacklist-micr1234",
	"EGAD50000001950/filtered_pass-orientation-exome-blacklist",
	"EGAD50000001950/filtered_pass-orientation-exome",
	"EGAD50000001950/filtered_pass-alignment-exome-blacklist-micr1234",
	"EGAD50000001950/filtered_pass-alignment-exome-blacklist",
	"EGAD50000001950/filtered_pass-alignment-exome",
	"EGAD00001004066/somatic_filtered-exome-blacklist-micr1234",
	"EGAD00001004066/somatic_filtered-exome-blacklist",
	"EGAD00001004066/somatic_filtered-exome"
)

# Models to omit from plots. Colors and alphas are configured in
# common-ffpe-snvf/R/plot.R.
exclude_models <- c("microsec")

models <- c(
	"mobsnvf" = "MOBSNVF",
	"vafsnvf" = "VAFSNVF",
	"gatk-obmm" = "GATK-LROM",
	"sobdetector" = "SOBDetector",
	"ideafix" = "Ideafix",
	"ffpolish" = "FFPolish",
	"ffperase" = "FFPErase",
	"firevat" = "FIREVAT",
	"fifa" = "FIFA",
	"gatk-fbob" = "GATK-FBOB",
	"deepsomatic" = "DeepSomatic",
	"ciscall" = "cisCall"
)

# `model` is stored as a factor whose levels are alphabetical. Indexing the
# named `models` vector with that factor would use the integer level codes and
# silently relabel every model. Map through character values instead and pin
# the factor levels to the intended legend order.
relabel_models <- function(x, mapping) {
	raw <- as.character(x)
	missing <- setdiff(unique(raw), names(mapping))
	if (length(missing) > 0) {
		stop("Unmapped model(s): ", paste(missing, collapse = ", "))
	}
	factor(unname(mapping[raw]), levels = unname(mapping))
}

for (dset_dir in dset_dirs){

	message(sprintf("Processing: %s", dset_dir))

	## Set output directory
	outdir_root <- file.path(dset_dir, "plots")

	## Make a vector with paths to all the precrec eval objects
	roc_coord_paths <- list_coordinates(file.path(dset_dir, "roc-prc-auc/precrec"), "all-models_roc_coordinates")
	prc_coord_paths <- list_coordinates(file.path(dset_dir, "roc-prc-auc/precrec"), "all-models_prc_coordinates")

	stopifnot(length(roc_coord_paths) == length(prc_coord_paths))
	if (length(roc_coord_paths) == 0) {
		stop("No eval outputs found for: ", dset_dir)
	}

	## Create plots for each of the evaluated samples
	message("Creating ROC PRC plot for:")

	outdir <- file.path(outdir_root, "roc_prc_plots")
	dir.create(file.path(outdir, "roc"), recursive = TRUE, showWarnings = FALSE)
	dir.create(file.path(outdir, "prc"), recursive = TRUE, showWarnings = FALSE)

	for (i in seq_along(roc_coord_paths)) {
		sample_name <- match_return_sample_name(roc_coord_paths[i], prc_coord_paths[i])
		baseline_precision <- get_baseline_precision(dset_dir, sample_name)
		message(sprintf("\t %d. %s", i, sample_name))

		roc_coord <- read_coordinates(roc_coord_paths[i])
		prc_coord <- read_coordinates(prc_coord_paths[i])
		roc_coord <- roc_coord[!roc_coord$model %in% exclude_models, , drop = FALSE]
		prc_coord <- prc_coord[!prc_coord$model %in% exclude_models, , drop = FALSE]
		roc_coord$model <- relabel_models(roc_coord$model, models)
		prc_coord$model <- relabel_models(prc_coord$model, models)

		plots <- make_roc_prc_plot(
			roc_coord,
			prc_coord,
			baseline_precision = baseline_precision
		)

		qdraw(plots$roc_prc, file.path(outdir, paste0(sample_name, "_roc_prc_plot.pdf")), width = 13, height = 7)
		qdraw(plots$roc, file.path(outdir, "roc", paste0(sample_name, "_roc_plot.pdf")), width = 7, height = 7)
		qdraw(plots$prc, file.path(outdir, "prc", paste0(sample_name, "_prc_plot.pdf")), width = 7, height = 7)
	}
}
