#!/usr/bin/env python3
"""Shared subsetting helpers for FFPE model outputs.

Supported operations:
  * semi-join to a target VCF set (alignment / blacklist subsets)
  * anti-join to MicroSEC artifacts (msec_filter_1234)

Tools are listed in ``TOOL_PATTERNS``; append a model there to make it
available to every exclude_* script automatically.
"""

from __future__ import annotations

import sys
from collections import OrderedDict
from pathlib import Path

import polars as pl
from tqdm import tqdm

import dataset_config as cfg

sys.path.append(str(cfg.REPO_ROOT / "common-ffpe-snvf" / "python"))
from common import read_variants  # noqa: E402

# Model name -> output filename glob.  Add new tools here.
TOOL_PATTERNS = OrderedDict([
	("mobsnvf", "*.mobsnvf.snv"),
	("vafsnvf", "*.vafsnvf.snv"),
	("sobdetector", "*.sobdetector.snv"),
	("ideafix", "*.ideafix.tsv"),
	("gatk-obmm", "*.gatk-obmm.tsv"),
	("ffpolish", "*.ffpolish.tsv"),
	("ffperase", "*.ffperase.tsv"),
	("firevat", "*.firevat.tsv"),
	("fifa", "*.fifa.tsv"),
	("gatk-fbob", "*.gatk-fbob.tsv"),
	("deepsomatic", "*.deepsomatic.tsv"),
])


def _resolve_tools(tools: list[str] | None) -> list[str]:
	if tools is None:
		return list(TOOL_PATTERNS)
	unknown = [t for t in tools if t not in TOOL_PATTERNS]
	if unknown:
		raise KeyError(f"Unknown tool(s): {unknown}. Known: {list(TOOL_PATTERNS)}")
	return [t for t in TOOL_PATTERNS if t in tools]


def get_model_paths(
	dataset: str,
	variant_set: str,
	tools: list[str] | None = None,
) -> list[Path]:
	"""Return model result paths for selected tools in a dataset/variant set."""
	base_dir = cfg.ffpe_dataset_dir(dataset) / variant_set
	paths: list[Path] = []
	for tool in _resolve_tools(tools):
		paths.extend(base_dir.glob(f"*/*/{TOOL_PATTERNS[tool]}"))
	return sorted(paths)


def _get_filtering_summary(
	sample_name: str,
	model: str,
	source_variant_set: str,
	target_variant_set: str,
	output_variant_set: str,
	source_variants: pl.DataFrame,
	target_variants: pl.DataFrame,
	filtered_snvf: pl.DataFrame,
) -> dict:
	n_orig = source_variants.height
	n_target = target_variants.height
	n_filtered = filtered_snvf.height
	return {
		"source_var_set": source_variant_set,
		"target_var_set": target_variant_set,
		"output_var_set": output_variant_set,
		"sample_name": sample_name,
		"model": model,
		"n_var_source": n_orig,
		"n_var_target": n_target,
		"n_var_output": n_filtered,
		"n_var_removed": n_orig - n_filtered,
		"pct_removed": ((n_orig - n_filtered) / n_orig) * 100 if n_orig else 0.0,
	}


def _write_summary(dataset: str, output_variant_set: str, summary_name: str, rows: list[dict]) -> Path:
	path = cfg.ffpe_dataset_dir(dataset) / output_variant_set / f"{summary_name}_filtering-summary.tsv"
	path.parent.mkdir(parents=True, exist_ok=True)
	pl.DataFrame(rows).write_csv(path, separator="\t")
	print(f"Wrote {path}")
	return path


def _join_ffperase(snvf: pl.DataFrame, target: pl.DataFrame, how: str) -> pl.DataFrame:
	return snvf.join(
		target,
		left_on=["CHR", "START", "REF", "ALT"],
		right_on=["chrom", "pos", "ref", "alt"],
		how=how,
	)


def semi_join_models(
	dataset: str,
	source_variant_set: str,
	target_variant_set: str,
	output_variant_set: str,
	tools: list[str] | None = None,
	summary_name: str = "semi-join-exclusion",
	vcf_ext: str = "vcf.gz",
) -> list[Path]:
	"""Keep only model rows whose variant exists in the target VCF set."""
	print(
		f"Dataset: {dataset} | Source: {source_variant_set} | "
		f"Target VCF: {target_variant_set} | Output: {output_variant_set}"
	)
	target_dir = cfg.vcf_dir(dataset, target_variant_set)
	paths = get_model_paths(dataset, source_variant_set, tools=tools)
	rows: list[dict] = []
	written: list[Path] = []

	for path in tqdm(paths):
		model = path.parts[-3]
		sample_name = path.parts[-2]
		fname = path.name
		snvf = pl.read_csv(path, separator="\t", infer_schema_length=1000)
		target_path = target_dir / sample_name / f"{sample_name}.{vcf_ext}"
		if not target_path.exists():
			print(f"[warn] target VCF missing for {sample_name}: {target_path}")
			continue
		target = read_variants(str(target_path))
		if model == "ffperase":
			filtered = _join_ffperase(snvf, target, how="semi")
		else:
			filtered = snvf.join(target, on=["chrom", "pos", "ref", "alt"], how="semi")
		outdir = cfg.model_output_dir(dataset, output_variant_set, model, sample_name)
		outdir.mkdir(parents=True, exist_ok=True)
		filtered.write_csv(outdir / fname, separator="\t")
		written.append(outdir / fname)
		rows.append(_get_filtering_summary(
			sample_name, model, source_variant_set, target_variant_set,
			output_variant_set, snvf, target, filtered,
		))

	_write_summary(dataset, output_variant_set, summary_name, rows)
	return written


def anti_join_microsec(
	dataset: str,
	source_variant_set: str,
	microsec_variant_set: str,
	output_variant_set: str,
	tools: list[str] | None = None,
	msec_filter_col: str = "msec_filter_1234",
	summary_name: str = "microsec-exclusion",
) -> list[Path]:
	"""Remove variants flagged by MicroSEC ``msec_filter_1234``."""
	print(
		f"Dataset: {dataset} | Source: {source_variant_set} | "
		f"MicroSEC: {microsec_variant_set} | Output: {output_variant_set}"
	)
	msec_dir = cfg.REPO_ROOT / "microsec" / dataset / microsec_variant_set
	paths = get_model_paths(dataset, source_variant_set, tools=tools)
	rows: list[dict] = []
	written: list[Path] = []

	for path in tqdm(paths):
		model = path.parts[-3]
		sample_name = path.parts[-2]
		fname = path.name
		snvf = pl.read_csv(path, separator="\t", infer_schema_length=1000)
		msec_path = msec_dir / sample_name / f"{sample_name}.microsec.tsv"
		if not msec_path.exists():
			print(f"[warn] MicroSEC result missing for {sample_name}: {msec_path}")
			continue
		msec = pl.read_csv(
			msec_path, separator="\t", infer_schema_length=100000,
			null_values="NA",
		).with_columns(pl.col("Pos").cast(pl.Int64))
		artifacts = msec.filter(pl.col(msec_filter_col).is_not_null())
		if model == "ffperase":
			filtered = snvf.join(
				artifacts, left_on=["CHR", "START", "REF", "ALT"],
				right_on=["Chr", "Pos", "Ref", "Alt"], how="anti",
			)
		else:
			filtered = snvf.join(
				artifacts, left_on=["chrom", "pos", "ref", "alt"],
				right_on=["Chr", "Pos", "Ref", "Alt"], how="anti",
			)
		outdir = cfg.model_output_dir(dataset, output_variant_set, model, sample_name)
		outdir.mkdir(parents=True, exist_ok=True)
		filtered.write_csv(outdir / fname, separator="\t")
		written.append(outdir / fname)
		rows.append(_get_filtering_summary(
			sample_name, model, source_variant_set, microsec_variant_set,
			output_variant_set, snvf, artifacts, filtered,
		))

	_write_summary(dataset, output_variant_set, summary_name, rows)
	return written
