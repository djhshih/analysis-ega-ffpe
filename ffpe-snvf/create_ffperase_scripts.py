#!/usr/bin/env python3
"""Create FFPErase batch scripts for EGA FFPE tumours.

FFPErase needs per-sample median coverage and insert size, so this script is
separate from the generic artifact-filter creator.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from statistics import median

import polars as pl
import pysam
import subprocess

import dataset_config as cfg

repo_root = cfg.REPO_ROOT


def calculate_median_insert_size(bam_path, max_reads=2_000_000, threads=1):
	"""Compute median insert size from proper pairs."""
	sizes = []
	n_zero_tlen = 0

	with pysam.AlignmentFile(bam_path, "rb", threads=threads) as bam:
		for read in bam:
			if len(sizes) >= max_reads:
				break
			if (
				read.is_proper_pair
				and not read.is_secondary
				and not read.is_supplementary
				and not read.is_duplicate
				and not read.is_unmapped
			):
				if read.template_length == 0:
					n_zero_tlen += 1
					continue
				sizes.append(abs(read.template_length))

	if n_zero_tlen:
		print(f"Skipped {n_zero_tlen} proper-pair reads with TLEN=0 in {bam_path}")

	if not sizes:
		raise ValueError(f"No valid proper pairs found in {bam_path}")

	return int(median(sizes))


def calculate_median_coverage(
	bam_path,
	bed_path,
	threads=2,
	min_mapq=20,
	tmp_outdir="mosdepth",
	skip_if_exists=True,
):
	"""Run mosdepth on a BAM restricted to ``bed_path`` and return median coverage."""
	bam_path = Path(bam_path)
	bed_path = Path(bed_path)
	tmp_outdir = Path(tmp_outdir)
	tmp_outdir.mkdir(exist_ok=True, parents=True)

	sample_name = bam_path.name.split(".")[0]
	prefix = tmp_outdir / sample_name
	dist_file = tmp_outdir / f"{sample_name}.mosdepth.region.dist.txt"

	if skip_if_exists and dist_file.exists():
		print(f"[mosdepth] Found existing {dist_file}, skipping run.")
	else:
		cmd = [
			"mosdepth",
			"--by", str(bed_path),
			"--no-per-base",
			"--threads", str(threads),
			"--mapq", str(min_mapq),
			str(prefix),
			str(bam_path),
		]
		print(f"[mosdepth] Running: {' '.join(cmd)}")
		try:
			subprocess.run(cmd, check=True)
		except FileNotFoundError as e:
			raise RuntimeError(
				"mosdepth executable not found in PATH. Install it or activate the right env."
			) from e
		except subprocess.CalledProcessError as e:
			raise RuntimeError(
				f"mosdepth failed with exit code {e.returncode} for {bam_path}"
			) from e

	if not dist_file.exists():
		raise FileNotFoundError(f"Expected mosdepth output not found: {dist_file}")

	mosdepth_dist = pl.read_csv(
		dist_file,
		separator="\t",
		has_header=False,
		new_columns=["chrom", "depth", "proportion"],
	)
	median_cov = (
		mosdepth_dist
		.filter((pl.col("chrom") == "total") & (pl.col("proportion") >= 0.5))
		.sort("depth", descending=True)
		.select("depth")
		.head(1)
		.item()
	)
	return median_cov


def create_ffperase_scripts(
	dataset: str,
	variant_set: str | None = None,
	script_root: Path | None = None,
) -> list[Path]:
	"""Generate one FFPErase script per FFPE tumour."""
	cfg.get_config(dataset)
	if variant_set is None:
		variant_set = cfg.get_config(dataset)["base_variant_set"]
	samples = cfg.get_ffpe_tumors(dataset)
	coverage_bed = repo_root / cfg.get_config(dataset)["coverage_bed"]
	ffperase_bed = repo_root / cfg.get_config(dataset)["ffperase_bed"]
	ffperase_launcher = repo_root / "common-ffpe-snvf/templates/ffpe-snvf/ffperase.sh"
	ref_path = repo_root / "data/ref/Homo_sapiens_assembly38.fasta"

	script_root = (
		Path(script_root)
		if script_root is not None
		else repo_root / "ffpe-snvf" / cfg.script_dirname(dataset, "ffperase")
	)
	script_root.mkdir(parents=True, exist_ok=True)
	mosdepth_dir = repo_root / "ffpe-snvf" / "mosdepth" / dataset / "coverage-regions"
	written: list[Path] = []

	for i, sample_name in enumerate(samples, start=1):
		bam_path = cfg.require_bam(dataset, sample_name)
		vcf_path = cfg.vcf_path(dataset, variant_set, sample_name)
		if not vcf_path.exists():
			print(f"[warn] VCF missing for {sample_name}: {vcf_path}")
			continue

		print(f"{i}. {dataset} / {variant_set} / {sample_name}")
		ins_size = calculate_median_insert_size(bam_path)
		coverage = calculate_median_coverage(bam_path, coverage_bed, tmp_outdir=mosdepth_dir)

		result_outdir = cfg.model_output_dir(dataset, variant_set, "ffperase", sample_name)
		result_outdir.mkdir(parents=True, exist_ok=True)
		script_path = script_root / f"{sample_name}_ffperase.sh"
		script_path.write_text(
			f"""#!/usr/bin/env bash
set -euo pipefail

bash {ffperase_launcher} \\
	--vcf           {vcf_path} \\
	--bam           {bam_path} \\
	--reference     {ref_path} \\
	--bed           {ffperase_bed} \\
	--coverage      {coverage} \\
	--median-insert {ins_size} \\
	--sample-name   {sample_name} \\
	--step          full \\
	--mutation-type snvs \\
	--outdir        {result_outdir}
"""
		)
		written.append(script_path)
		print(f"\tcoverage={coverage}, insert={ins_size}, script={script_path}")

	print(f"{dataset} / {variant_set}: {len(written)} FFPErase scripts")
	return written


def main() -> None:
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument(
		"--dataset",
		default=None,
	)
	parser.add_argument(
		"--variant-set",
		default=None,
	)
	args = parser.parse_args()

	if args.dataset is None and args.variant_set is None:
		create_ffperase_scripts("EGAD00001004066", "somatic_filtered-exome")
		create_ffperase_scripts("EGAD50000001950", "filtered_pass-orientation-exome")
		return

	if not args.dataset or not args.variant_set:
		parser.error("--dataset and --variant-set are required when arguments are supplied")
	create_ffperase_scripts(args.dataset, args.variant_set)


if __name__ == "__main__":
	main()
