#!/usr/bin/env python3
"""Shared batch-script creators for the EGA FFPE SNV-filter models."""

from __future__ import annotations

import os
import textwrap
from pathlib import Path

import dataset_config as cfg

STANDARD_MODELS = [
	"mobsnvf",
	"vafsnvf",
	"sobdetector",
	"ideafix",
	"ffpolish",
	"fifa",
	"gatk-fbob",
	"deepsomatic",
]

TEMPLATES = {
	"mobsnvf": "common-ffpe-snvf/templates/ffpe-snvf/mobsnvf.sh.template",
	"vafsnvf": "common-ffpe-snvf/templates/ffpe-snvf/vafsnvf.sh.template",
	"sobdetector": "common-ffpe-snvf/templates/ffpe-snvf/sobdetector.sh.template",
	"fifa": "common-ffpe-snvf/templates/ffpe-snvf/fifa.sh.template",
	"gatk-fbob": "common-ffpe-snvf/templates/ffpe-snvf/gatk-fbob.sh.template",
	"ideafix": "ffpe-snvf/ideafix_safe.R",
	"deepsomatic": "common-ffpe-snvf/templates/ffpe-snvf/deepsomatic.py",
	"firevat": "common-ffpe-snvf/templates/ffpe-snvf/firevat.R",
}


def repo_path(relative: str) -> Path:
	return cfg.REPO_ROOT / relative


def _script_path(dataset: str, model: str, sample: str, script_root: Path | None) -> Path:
	script_root = (
		Path(script_root)
		if script_root is not None
		else repo_path("ffpe-snvf") / cfg.script_dirname(dataset, model)
	)
	script_root.mkdir(parents=True, exist_ok=True)
	return script_root / f"{model}_{dataset}_{sample}.sh"


def _standard_script(
	dataset: str,
	variant_set: str,
	model: str,
	sample: str,
) -> str:
	vcf_path = cfg.vcf_path(dataset, variant_set, sample)
	bam_path = cfg.require_bam(dataset, sample)
	outdir = cfg.model_output_dir(dataset, variant_set, model, sample)
	ref_path = repo_path("data/ref/Homo_sapiens_assembly38.fasta")
	template = repo_path(TEMPLATES[model]) if model in TEMPLATES else None

	if model == "ideafix":
		return textwrap.dedent(
			f"""\
			#!/usr/bin/env bash
			set -euo pipefail
			Rscript '{template}' --vcf '{vcf_path}' --ref '{ref_path}' --outdir '{outdir}'
			"""
		)

	if model == "ffpolish":
		return textwrap.dedent(
			f"""\
			#!/usr/bin/env bash
			set -euo pipefail
			ffpolish filter -o '{outdir}' -p '{sample}' '{ref_path}' '{vcf_path}' '{bam_path}'
			"""
		)

	if model == "fifa":
		return textwrap.dedent(
			f"""\
			#!/usr/bin/env bash
			set -euo pipefail
			FIFA_OUTPUT_FORMAT=tsv bash '{template}' '{bam_path}' '{vcf_path}' '{outdir}' '{ref_path}' '{sample}'
			"""
		)

	if model == "gatk-fbob":
		artifact_dir = repo_path("ffpe-snvf") / dataset / "gatk-fbob_artifacts"
		return textwrap.dedent(
			f"""\
			#!/usr/bin/env bash
			set -euo pipefail
			GATK_FBOB_ARTIFACT_DIR='{artifact_dir}' bash '{template}' '{bam_path}' '{vcf_path}' '{outdir}' '{ref_path}'
			"""
		)

	if model == "deepsomatic":
		normals = cfg.get_normals(dataset, sample)
		if not normals:
			raise ValueError(f"No matched normal found for {dataset}/{sample}")
		normal_args = " \\\n\t".join(
			f"--normal-bam '{cfg.require_bam(dataset, normal)}'"
			for normal in normals
		)
		regions = repo_path(cfg.get_config(dataset)["deepsomatic_regions"])
		return textwrap.dedent(
			f"""\
			#!/usr/bin/env bash
			set -euo pipefail
			module load singularity/3.8.0
			python '{template}' \\
				--mutect2-vcf '{vcf_path}' \\
				--tumor-bam '{bam_path}' \\
				{normal_args} \\
				--reference '{ref_path}' \\
				--outdir '{outdir}' \\
				--sample-name '{sample}' \\
				--model-type FFPE_WES \\
				--regions '{regions}' \\
				--table-format tsv
			"""
		)

	return textwrap.dedent(
		f"""\
		#!/usr/bin/env bash
		set -euo pipefail
		bash '{template}' '{bam_path}' '{vcf_path}' '{outdir}' '{ref_path}'
		"""
	)


def create_filtering_scripts(
	dataset: str,
	variant_set: str | None = None,
	models: list[str] | None = None,
	script_root: Path | None = None,
) -> list[Path]:
	"""Create per-sample filter scripts for all FFPE tumours in a dataset."""
	if variant_set is None:
		variant_set = cfg.get_config(dataset)["base_variant_set"]
	models = models or STANDARD_MODELS
	written: list[Path] = []
	samples = cfg.get_ffpe_tumors(dataset)
	print(f"{dataset} / {variant_set}: {len(samples)} FFPE tumour samples")
	for model in models:
		for sample in samples:
			content = _standard_script(dataset, variant_set, model, sample)
			path = _script_path(dataset, model, sample, script_root)
			path.write_text(content)
			written.append(path)
		print(f"  {model}: {len(samples)} scripts")
	return written


def create_firevat_scripts(
	dataset: str,
	variant_set: str | None = None,
	script_root: Path | None = None,
) -> list[Path]:
	"""Create FIREVAT scripts for FFPE tumours in a dataset."""
	if variant_set is None:
		variant_set = cfg.get_config(dataset)["base_variant_set"]
	samples = cfg.get_ffpe_tumors(dataset)
	ref_genome = "hg38"
	config_path = repo_path(
		f"ffpe-snvf/firevat_configs/{cfg.get_config(dataset)['firevat_config']}"
	)
	template_path = repo_path(TEMPLATES["firevat"])
	script_root = (
		Path(script_root)
		if script_root is not None
		else repo_path("ffpe-snvf") / cfg.script_dirname(dataset, "firevat")
	)
	script_root.mkdir(parents=True, exist_ok=True)
	outdir_root = cfg.model_dir(dataset, variant_set, "firevat")
	written: list[Path] = []
	for sample in samples:
		vcf_path = cfg.vcf_path(dataset, variant_set, sample)
		content = textwrap.dedent(
			f"""\
			#!/usr/bin/env bash
			set -euo pipefail
			Rscript '{template_path}' \\
				--vcf '{vcf_path}' \\
				--config '{config_path}' \\
				--outdir '{outdir_root / sample}' \\
				--genome {ref_genome} \\
				--num-cores 1 \\
				--popsize 50 \\
				--maxiter 10 \\
				--run 5 \\
				--pmutation 0.1 \\
				--no-mutalisk
			"""
		)
		path = script_root / f"firevat_{dataset}_{sample}.sh"
		path.write_text(content)
		written.append(path)
	print(f"{dataset} / {variant_set}: {len(written)} FIREVAT scripts")
	return written


def create_model_scripts(
	dataset: str,
	model: str,
	variant_set: str | None = None,
) -> list[Path]:
	"""Create scripts for one model only.

	This is the function-style entry point used by the per-filter wrapper
	scripts and by ``create_all_scripts.py``.
	"""
	if model == "firevat":
		return create_firevat_scripts(dataset, variant_set)
	return create_filtering_scripts(dataset, variant_set, models=[model])
