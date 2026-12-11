# %%
from pathlib import Path
import textwrap
import re
from collections import defaultdict

# %%
fq_paths = list(Path("fq").glob("*.fastq.gz"))

# %%
fq_paths

# %%
pairs = defaultdict(dict)
for p in fq_paths:
    p = Path(p)
    # Allows optional trailing tag like _sw after _1 or _2
    m = re.match(r"(.+)_([12])(?:_[^.]+)?\.fastq\.gz$", p.name)
    if not m:
        raise ValueError(f"Unexpected filename pattern: {p}")
    sample_id, read = m.group(1), m.group(2)

    # Guard against accidental overwrites if both _1 and _1_sw existed
    if read in pairs[sample_id]:
        raise ValueError(f"Duplicate read {read} for {sample_id}: {pairs[sample_id][read]} vs {p}")

    pairs[sample_id][read] = p.resolve()

# Sanity check - make sure every sample has both reads
for sample_id, reads in pairs.items():
    assert "1" in reads and "2" in reads, f"Missing mate for {sample_id}: {reads}"

# %%
outdir_root = Path("fq_fastp").resolve()
outdir_root.mkdir(parents=True, exist_ok=True)

script_path = outdir_root / "scripts"
script_path.mkdir(parents=True, exist_ok=True)

# %%
def create_fastp_script(fq1_in, fq2_in, fq1_out, fq2_out, report_json, report_html, thread = 2):
	script = fr"""
		#!/usr/bin/env bash
		set -euo pipefail

		fastp -i {fq1_in} \
			-I {fq2_in} \
			-o {fq1_out} \
			-O {fq2_out} \
			-j {report_json} \
			-h {report_html} \
			--thread {thread}
		"""
	return textwrap.dedent(script).lstrip("\n")

# %%
for i, (sample_id, reads) in enumerate(pairs.items(), start=1):
    fq1_in, fq2_in = reads["1"], reads["2"]

    sample_outdir = outdir_root / sample_id
    sample_outdir.mkdir(parents=True, exist_ok=True)

    fq1_out = sample_outdir / f"{sample_id}_1.fastq.gz"
    fq2_out = sample_outdir / f"{sample_id}_2.fastq.gz"

    report_json = sample_outdir / f"{sample_id}.fastp.json"
    report_html = sample_outdir / f"{sample_id}.fastp.html"

    script_content = create_fastp_script(fq1_in, fq2_in, fq1_out, fq2_out, report_json, report_html)
    (script_path / f"{sample_id}.sh").write_text(script_content)

    print(f"[{i:02d}] Processed {sample_id}")


