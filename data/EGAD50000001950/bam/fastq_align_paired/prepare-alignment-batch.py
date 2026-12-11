# %%
#!/usr/bin/env python3

# Prepare json input files for WDL fastq_aligned_paired workflow 

import json
from pathlib import Path
import textwrap

project_root = Path("../../../..").resolve()

# %%
def existance_check(path: Path) -> Path:
    if path.exists():
        return path
    else:
        raise FileNotFoundError(str(path))

# %%
# absolute path is required in the json input files for WDL
wdl_path = existance_check(project_root / "common-ffpe-snvf/wdl/fastq_align_paired.wdl")

ref_root = existance_check(project_root / "data/ref")
ref_fname = 'Homo_sapiens_assembly38.fasta'

dataset = "EGAD50000001950"

rg_root = existance_check(project_root / f"data/{dataset}/rg")
fq_root = existance_check(project_root / f"data/{dataset}/fq_fastp")

wdl_inputs_dir = Path('wdl_inputs_json').resolve()
wdl_inputs_dir.mkdir(exist_ok=True, parents=True)

script_dir = Path("job").resolve()
script_dir.mkdir(exist_ok=True, parents=True)

# %%
ref_fpath = str(existance_check(ref_root / ref_fname))

# base wdl input
base = {
	'fastq_align_paired.fastq_bwa_mem_paired.ref_fasta': ref_fpath,
	'fastq_align_paired.fastq_bwa_mem_paired.ref_fasta_amb': ref_fpath + '.64.amb',
	'fastq_align_paired.fastq_bwa_mem_paired.ref_fasta_ann': ref_fpath + '.64.ann',
	'fastq_align_paired.fastq_bwa_mem_paired.ref_fasta_alt': ref_fpath + '.64.alt',
	'fastq_align_paired.fastq_bwa_mem_paired.ref_fasta_pac': ref_fpath + '.64.pac',
	'fastq_align_paired.fastq_bwa_mem_paired.ref_fasta_bwt': ref_fpath + '.64.bwt',
	'fastq_align_paired.fastq_bwa_mem_paired.ref_fasta_sa': ref_fpath + '.64.sa',
	'fastq_align_paired.fastq_bwa_mem_paired.cpu': 4,
	'fastq_align_paired.fastq_bwa_mem_paired.memory_gb': 12,
	'fastq_align_paired.fastq_bwa_mem_paired.preemptible_tries': 1,
	'fastq_align_paired.bam_sort_coord.cpu': 4,
	'fastq_align_paired.bam_sort_coord.memory_gb': 4,
	'fastq_align_paired.bam_sort_coord.preemptible_tries': 1,
}


# %%
fq_dirs = list(fq_root.glob("Lu*"))

# %%
for i, dir in enumerate(fq_dirs, start=1):

	sample_name = dir.name
	fastq_r1 = existance_check(dir / f"{sample_name}_1.fastq.gz")
	fastq_r2 = existance_check(dir / f"{sample_name}_2.fastq.gz")
	rg = existance_check(rg_root / f"{sample_name}.rg.txt")

	out = base.copy()
	out['fastq_align_paired.sample_id'] = sample_name
	out['fastq_align_paired.fastq_bwa_mem_paired.fastqs_r1'] = [str(fastq_r1)]
	out['fastq_align_paired.fastq_bwa_mem_paired.fastqs_r2'] = [str(fastq_r2)]
	out['fastq_align_paired.fastq_bwa_mem_paired.rg_header'] = str(rg)
	wdl_inputs_path = wdl_inputs_dir / f"{sample_name}.json"
	with open(wdl_inputs_path, 'w') as wdl_input_file:
		wdl_input_file.write(json.dumps(out, indent=True, sort_keys=True))

	exec_path = script_dir / f"{sample_name}.sh"
	execf_content = fr"""
		#!/usr/bin/env bash

		set -euo pipefail

		cromwell run {wdl_path} -i {wdl_inputs_path}
		"""
	execf_content = textwrap.dedent(execf_content).lstrip("\n")
	exec_path.write_text(execf_content)

	print(f"{i}. Processed: {sample_name}")


