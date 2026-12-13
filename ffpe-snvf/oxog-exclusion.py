#!/usr/bin/env python
import polars as pl
import os
import glob
from tqdm import tqdm

repo_root = ".."

## Functions
def get_filtering_summary(
    sample_name: str,
    model: str,
    orig_var_set: str,
    new_var_set: str,
    snvf: pl.DataFrame,
    target_vars: pl.DataFrame,
    filtered_snvf: pl.DataFrame
) -> dict:

    n_orig = snvf.height
    n_target = target_vars.height
    n_filtered = filtered_snvf.height

    summary = {
        "original_var_set" : orig_var_set,
        "new_var_set" : new_var_set,
        "sample_name" : sample_name,
        "model" : model,
        "n_var_original" : n_orig,
        "n_var_target_set" : n_target,
        "n_var_filtered_snvf": n_filtered,
        "n_var_removed" : n_orig - n_filtered,
        "pct_removed" : ((n_orig - n_filtered) / n_orig) * 100
    }

    return summary


def get_ffpe_snvf_paths(dataset: str, variant_set: str) -> list:
	"""
	Returns the path for each FFPE SNVF model's
	results for a specified variant set and dataset
	"""

	paths = sorted(
		glob.glob(f"{repo_root}/ffpe-snvf/{dataset}/{variant_set}/*/*/*.mobsnvf.snv") +
		glob.glob(f"{repo_root}/ffpe-snvf/{dataset}/{variant_set}/*/*/*.vafsnvf.snv") +
		glob.glob(f"{repo_root}/ffpe-snvf/{dataset}/{variant_set}/*/*/*.sobdetector.snv") +
		glob.glob(f"{repo_root}/ffpe-snvf/{dataset}/{variant_set}/*/*/*.ideafix.tsv") +
		glob.glob(f"{repo_root}/ffpe-snvf/{dataset}/{variant_set}/*/*/*.gatk-obmm.tsv") +
		glob.glob(f"{repo_root}/ffpe-snvf/{dataset}/{variant_set}/*/*/*.ffpolish.tsv") +
		glob.glob(f"{repo_root}/ffpe-snvf/{dataset}/{variant_set}/*/*/*.ffperase.tsv") +
		glob.glob(f"{repo_root}/ffpe-snvf/{dataset}/{variant_set}/*/*/*.firevat.tsv")
	)

	return paths


def filter_dataset(dataset: str, source_variant_set: str, target_vcf_set:str, out_variant_set:str) -> None:

	print(f"Processing Dataset: {dataset} | Variant Set: {source_variant_set} | Target VCF Set: {target_vcf_set} | Output Set: {out_variant_set}")

	vcf_dir = f"{repo_root}/vcf/{dataset}/{target_vcf_set}"

	ffpe_snvf_paths = get_ffpe_snvf_paths(dataset, source_variant_set)
	filtering_summary = []

	for path in tqdm(ffpe_snvf_paths):
		model = path.split("/")[-3]
		sample_name = path.split("/")[-2]
		fname = os.path.basename(path)

		## Read FFPE filtering model's results
		snvf = pl.read_csv(path, separator="\t", infer_schema_length=1000)

		target_vars_path = f"{vcf_dir}/{sample_name}/{sample_name}.vcf.gz"
		target_vars = pl.read_csv(target_vars_path, separator="\t", comment_prefix="##", columns=["#CHROM", "POS", "REF", "ALT"]).rename(lambda x: x.lstrip("#").lower())

		if model == "ffperase":
			filtered_snvf = snvf.join(target_vars, left_on=["CHR", "START", "REF", "ALT"], right_on=["chrom", "pos", "ref", "alt"], how="semi")
		else:
			filtered_snvf = snvf.join(target_vars, on = ["chrom", "pos", "ref", "alt"], how="semi")

		## Write filterd variants to disk
		filtered_snvf_outdir = f"{repo_root}/ffpe-snvf/{dataset}/{out_variant_set}/{model}/{sample_name}"
		os.makedirs(filtered_snvf_outdir, exist_ok=True)

		filtered_snvf.write_csv(f"{filtered_snvf_outdir}/{fname}", separator="\t")

		## Generate Filtering Summary
		sample_filtering_summary = get_filtering_summary(
			sample_name,
			model,
			source_variant_set,
			target_vcf_set,
			snvf,
			target_vars,
			filtered_snvf
		)

		filtering_summary.append(sample_filtering_summary)

	pl.DataFrame(filtering_summary).write_csv(f"{dataset}/{out_variant_set}/{os.path.basename(__file__).split(".")[0]}_filtering-summary.tsv", separator="\t")


# ## SNVF MICR Filtering
filter_dataset(
		dataset = "EGAD00001004066",
		source_variant_set = "somatic_filtered-exome-blacklist-micr1234",
		target_vcf_set = "somatic_filtered-exome-blacklist-oxogsnvf",
		out_variant_set = "somatic_filtered-exome-blacklist-oxogsnvf-micr1234"
	)
