#!/usr/bin/env python3
"""Build FFPE-vs-matched-FF ground-truth tables.

For each FFPE tumour, the ground truth is the union of variants seen in the
matched fresh-frozen tumours from the same case. The table is built once on the
master/base variant set. Interval-filtered branches only remove variants, so
they reuse the master truth table and the evaluation merge restricts it to the
variants present in each branch.

Depth-filtered branches can change the frozen-normal variant set as well, so
they are not covered by the default master-table calls below.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import polars as pl

sys.path.append(str(Path(__file__).resolve().parents[1] / "ffpe-snvf"))
import dataset_config as cfg  # noqa: E402

sys.path.append(str(cfg.REPO_ROOT / "common-ffpe-snvf" / "python"))
from common import read_variants, snv_filter  # noqa: E402

repo_root = cfg.REPO_ROOT

logging.basicConfig(
	stream=sys.stdout,
	level=logging.INFO,
	format="%(message)s",
	force=True,
)


def process_dataset(dataset: str, variant_set: str) -> None:
	"""Create master ground-truth parquet tables for all FFPE tumours."""
	dataset_name = cfg.get_config(dataset)["display_name"]
	logging.info(f"Processing dataset: {dataset}, variant set: {variant_set}")

	ffpe_samples = cfg.get_ffpe_tumors(dataset)

	logging.info(f"Found {len(ffpe_samples)} FFPE tumour samples")

	for i, ffpe_sample_name in enumerate(ffpe_samples, start=1):
		ffpe_path = cfg.vcf_path(dataset, variant_set, ffpe_sample_name)
		if not ffpe_path.exists():
			logging.warning(f"  Missing FFPE VCF: {ffpe_path}")
			continue

		logging.info(f"{i}. Processing FFPE sample: {ffpe_sample_name}")
		ffpe = (
			read_variants(str(ffpe_path))
			.pipe(snv_filter)
			.with_columns(
				pl.lit(dataset_name).alias("dataset"),
				pl.lit(ffpe_sample_name).alias("sample_name"),
			)
			.select(["dataset", "sample_name", "chrom", "pos", "ref", "alt"])
		)

		ff_sample_names = cfg.get_matched_ffs(dataset, ffpe_sample_name)
		logging.info(f"\t{len(ff_sample_names)} matched fresh frozen samples found")
		if not ff_sample_names:
			logging.warning(f"\tNo matched FF samples for {ffpe_sample_name}")

		for j, ff_sample in enumerate(ff_sample_names, start=1):
			ff_sample_path = cfg.vcf_path(dataset, variant_set, ff_sample)
			ff_col_name = f"in_ff_{j}"
			logging.info(f"\t\tComparing with frozen sample {j}: {ff_sample}")
			ff = (
				read_variants(str(ff_sample_path))
				.pipe(snv_filter)
				.with_columns(pl.lit(True).alias(ff_col_name))
			)
			ffpe = (
				ffpe
				.join(ff, how="left", on=["chrom", "pos", "ref", "alt"])
				.with_columns(pl.col(ff_col_name).fill_null(False))
			)

		ff_cols = [col for col in ffpe.columns if "in_ff_" in col]
		ffpe = ffpe.with_columns(pl.any_horizontal(ff_cols).alias("truth"))

		outdir = repo_root / "ground-truth" / dataset / variant_set / ffpe_sample_name
		outdir.mkdir(parents=True, exist_ok=True)
		outpath = outdir / f"{ffpe_sample_name}.ground-truth.parquet"
		ffpe.write_parquet(outpath, compression = "snappy")
		logging.info(f"\tGround-truth written to: {outpath}")


def main() -> None:
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--dataset", default=None)
	parser.add_argument("--variant-set", default=None)
	args = parser.parse_args()

	if args.dataset is None and args.variant_set is None:
		process_dataset("EGAD00001004066", "somatic_filtered-exome")
		process_dataset("EGAD50000001950", "filtered_pass-orientation-exome")
		return

	if not args.dataset or not args.variant_set:
		parser.error("--dataset and --variant-set are required when arguments are supplied")
	process_dataset(args.dataset, args.variant_set)


if __name__ == "__main__":
	main()
