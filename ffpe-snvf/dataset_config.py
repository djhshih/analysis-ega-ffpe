#!/usr/bin/env python3
"""Shared dataset configuration for the EGA FFPE SNV-filter scripts.

Dataset-specific paths and annotation conventions are kept in one place so the
batch creation and exclusion scripts can run for multiple datasets without
hard-coded sample prefixes.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

REPO_ROOT = Path(__file__).resolve().parents[1]

# Directory layout:
#   vcf/<dataset>/<variant_set>/<sample>/<sample>.vcf.gz
#   ffpe-snvf/<dataset>/<variant_set>/<model>/<sample>/<sample>.<model>.*
DATASETS = {
	"EGAD00001004066": {
		"annot": "annot/EGAD00001004066/sample_annotations.tsv",
		"bam_root": "data/EGAD00001004066/bam",
		"sample_type_col": "sample_type",
		"tumor_value": "Tumoral",
		"normal_value": "Normal",
		"preservation_col": "preservation",
		"ffpe_value": "FFPE",
		"ff_value": "Frozen",
		"case_col": "case_id",
		"base_variant_set": "somatic_filtered-exome",
		"exome_bed": "data/regions/sureselect-all-exon-v5_hg38_regions_200bp-pad.bed",
		"coverage_bed": "data/regions/sureselect-all-exon-v5_hg38_regions_clean.bed",
		"ffperase_bed": "data/regions/sureselect-all-exon-v5_hg38_regions_200bp-pad.bed",
		"deepsomatic_regions": "data/regions/sureselect-all-exon-v5_hg38_regions_200bp-pad.bed",
		"firevat_config": "GATK4_Mutect2_config_Tumor_Normal_SB.json",
		"display_name": "EGA_Bonnet18",
	},
	"EGAD50000001950": {
		"annot": "annot/EGAD50000001950/sample_annotations.tsv",
		"bam_root": "data/EGAD50000001950/bam",
		"sample_type_col": "sample_type",
		"tumor_value": "Tumor",
		"normal_value": "Normal",
		"preservation_col": "preservation",
		"ffpe_value": "FFPE",
		"ff_value": "Fresh Frozen",
		"case_col": "case_id",
		"base_variant_set": "filtered_pass-orientation-exome",
		"exome_bed": "data/regions/sureselect-hs-human-all-exon-v8_hg38_regions_200bp-pad.bed",
		"coverage_bed": "data/regions/sureselect-hs-human-all-exon-v8_hg38_regions_clean.bed",
		"ffperase_bed": "data/regions/sureselect-hs-human-all-exon-v8_hg38_regions_200bp-pad.bed",
		"deepsomatic_regions": "data/regions/sureselect-hs-human-all-exon-v8_hg38_regions_200bp-pad.bed",
		# Mutect2 writes the normal sample first ($10) and the tumour second ($11).
		"firevat_config": "GATK4_Mutect2_config_Normal_Tumor_SB.json",
		"display_name": "EGA_EGAD50000001950",
	},
}


def get_config(dataset: str) -> dict:
	if dataset not in DATASETS:
		raise KeyError(f"Unknown EGA dataset: {dataset}. Known: {sorted(DATASETS)}")
	return DATASETS[dataset]


def annot_path(dataset: str) -> Path:
	return REPO_ROOT / get_config(dataset)["annot"]


def read_annot(dataset: str) -> pl.DataFrame:
	return pl.read_csv(annot_path(dataset), separator="\t")


def _sample_type_mask(dataset: str, value: str):
	cfg = get_config(dataset)
	return pl.col(cfg["sample_type_col"]) == value


def _preservation_mask(dataset: str, value: str):
	cfg = get_config(dataset)
	return pl.col(cfg["preservation_col"]) == value


def get_ffpe_tumors(dataset: str) -> list[str]:
	"""Return FFPE tumour sample names for a dataset, in annotation order."""
	cfg = get_config(dataset)
	annot = read_annot(dataset)
	return (
		annot.filter(
			_sample_type_mask(dataset, cfg["tumor_value"])
			& _preservation_mask(dataset, cfg["ffpe_value"])
		)
		.get_column("sample_name")
		.to_list()
	)


def get_frozen_tumors(dataset: str) -> list[str]:
	cfg = get_config(dataset)
	annot = read_annot(dataset)
	return (
		annot.filter(
			_sample_type_mask(dataset, cfg["tumor_value"])
			& _preservation_mask(dataset, cfg["ff_value"])
		)
		.get_column("sample_name")
		.to_list()
	)


def get_sample_row(dataset: str, sample_name: str) -> dict:
	annot = read_annot(dataset)
	rows = annot.filter(pl.col("sample_name") == sample_name)
	if rows.height != 1:
		raise ValueError(f"Expected exactly one annotation row for {sample_name!r}; found {rows.height}")
	return rows.row(0, named=True)


def get_case_id(dataset: str, sample_name: str) -> str:
	cfg = get_config(dataset)
	return str(get_sample_row(dataset, sample_name)[cfg["case_col"]])


def get_matched_ffs(dataset: str, sample_name: str) -> list[str]:
	"""Fresh-frozen tumour samples from the same case as ``sample_name``."""
	cfg = get_config(dataset)
	case_id = get_case_id(dataset, sample_name)
	annot = read_annot(dataset)
	return (
		annot.filter(
			(pl.col(cfg["case_col"]) == case_id)
			& _sample_type_mask(dataset, cfg["tumor_value"])
			& _preservation_mask(dataset, cfg["ff_value"])
		)
		.get_column("sample_name")
		.to_list()
	)


def get_normals(dataset: str, sample_name: str) -> list[str]:
	"""Frozen matched normal sample(s) for ``sample_name``, from the same case.

	FFPE normals are deliberately excluded: DeepSomatic FFPE_WES must use the
	fresh-frozen normals for the case.
	"""
	cfg = get_config(dataset)
	case_id = get_case_id(dataset, sample_name)
	annot = read_annot(dataset)
	return (
		annot.filter(
			(pl.col(cfg["case_col"]) == case_id)
			& _sample_type_mask(dataset, cfg["normal_value"])
			& _preservation_mask(dataset, cfg["ff_value"])
		)
		.get_column("sample_name")
		.to_list()
	)


def get_all_normals(dataset: str, sample_name: str) -> list[str]:
	"""All matched normals (FFPE and frozen)."""
	cfg = get_config(dataset)
	case_id = get_case_id(dataset, sample_name)
	annot = read_annot(dataset)
	return (
		annot.filter(
			(pl.col(cfg["case_col"]) == case_id)
			& _sample_type_mask(dataset, cfg["normal_value"])
		)
		.get_column("sample_name")
		.to_list()
	)


def bam_path(dataset: str, sample_name: str) -> Path:
	return REPO_ROOT / get_config(dataset)["bam_root"] / sample_name / f"{sample_name}.bam"


def bai_path(dataset: str, sample_name: str) -> Path:
	bam = bam_path(dataset, sample_name)
	for candidate in (Path(str(bam) + ".bai"), bam.with_suffix(".bai")):
		if candidate.exists():
			return candidate
	return Path(str(bam) + ".bai")


def require_bam(dataset: str, sample_name: str) -> Path:
	path = bam_path(dataset, sample_name)
	if not path.exists():
		raise FileNotFoundError(f"BAM not found: {path}")
	return path


def vcf_dir(dataset: str, variant_set: str) -> Path:
	return REPO_ROOT / "vcf" / dataset / variant_set


def vcf_path(dataset: str, variant_set: str, sample_name: str, vcf_ext: str = "vcf.gz") -> Path:
	return vcf_dir(dataset, variant_set) / sample_name / f"{sample_name}.{vcf_ext}"


def ffpe_dataset_dir(dataset: str) -> Path:
	return REPO_ROOT / "ffpe-snvf" / dataset


def model_dir(dataset: str, variant_set: str, model: str) -> Path:
	return ffpe_dataset_dir(dataset) / variant_set / model


def model_output_dir(dataset: str, variant_set: str, model: str, sample_name: str) -> Path:
	return model_dir(dataset, variant_set, model) / sample_name


def script_dirname(dataset: str, model: str) -> str:
	"""Return the per-dataset script directory name for a model."""
	return f"script_{model}_{dataset}"
