#!/usr/bin/env python3
"""Extract GATK orientation-bias mixture-model scores from Mutect2 VCFs."""

from __future__ import annotations

import argparse
from pathlib import Path

import polars as pl
import vcformer as vcf
from tqdm import tqdm

import dataset_config as cfg


def get_gatk_obmm(vcf_path: Path) -> pl.DataFrame:
	"""Read a Mutect2 VCF and return the GATK OBMM probability score."""
	gatk_obmm = (
		vcf.read_vcf_as_polars(vcf_path, info_fields=["ROQ"], sample_fields=[])
		.explode("filters", "alts")
		.rename({"filters": "filter", "alts": "alt"})
		.rename(lambda x: x.lower())
		.select("chrom", "pos", "ref", "alt", "filter", "roq")
		.with_columns(obmm_prob=1 - (10 ** (-pl.col("roq") / 10)))
	)
	return gatk_obmm


def process_dataset(dataset: str, variant_set: str) -> None:
	print(f"Processing Dataset : {dataset} | Variant Set : {variant_set}")
	outdir_root = cfg.model_dir(dataset, variant_set, "gatk-obmm")
	samples = cfg.get_ffpe_tumors(dataset)
	for sample_name in tqdm(samples):
		vcf_path = cfg.vcf_path(dataset, variant_set, sample_name)
		if not vcf_path.exists():
			print(f"[warn] VCF missing for {sample_name}: {vcf_path}")
			continue
		outdir = outdir_root / sample_name
		outdir.mkdir(parents=True, exist_ok=True)
		gatk_res = get_gatk_obmm(vcf_path)
		gatk_res.write_csv(outdir / f"{sample_name}.gatk-obmm.tsv", separator="\t")


def main() -> None:
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument(
		"--dataset",
		action="append",
		default=None,
		help="Dataset accession; repeat for multiple datasets (default: all configured datasets).",
	)
	parser.add_argument(
		"--variant-set",
		action="append",
		default=None,
		help="Variant set under vcf/<dataset>; repeat for multiple sets (default: each dataset's base variant set).",
	)
	args = parser.parse_args()

	datasets = args.dataset or list(cfg.DATASETS)
	if args.variant_set and not args.dataset:
		parser.error("--variant-set requires --dataset")

	if args.variant_set:
		for dataset in datasets:
			for variant_set in args.variant_set:
				process_dataset(dataset, variant_set)
		return

	for dataset in datasets:
		process_dataset(dataset, cfg.get_config(dataset)["base_variant_set"])


if __name__ == "__main__":
	main()
