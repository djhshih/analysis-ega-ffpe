#!/bin/bash
# Restrict VCFs by minimum per-sample depth.
# Usage: filter_dp.sh <dataset> <variant_set> <out_variant_set> [min_dp]
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/.." && pwd)"

filter_dp() {
	if [[ $# -lt 3 ]]; then
		echo "Usage: filter_dp <dataset> <variant_set> <out_variant_set> [min_dp]" >&2
		return 1
	fi

	local dataset="$1"
	local variant_set="$2"
	local out_variant_set="$3"
	local min_dp="${4:-20}"

	local indir="${repo_root}/vcf/${dataset}/${variant_set}"
	local outdir="${repo_root}/vcf/${dataset}/${out_variant_set}"
	local filter_expression="MIN(FMT/DP)>=${min_dp}"

	echo -e "Dataset: ${dataset}"
	echo -e "Filtering Expression: $filter_expression"
	echo -e "Input directory: $indir"
	echo -e "Output directory: $outdir\n"

	local i=1
	for vcf in "$indir"/*/*.vcf.gz; do
		[[ -e "$vcf" ]] || continue

		local filename="${vcf##*/}"
		local sample_name="${filename%%.*}"
		local sample_outdir="${outdir}/${sample_name}"
		mkdir -p "$sample_outdir"

		echo -e "\t$i. Filtering: $filename"
		bcftools view -i "$filter_expression" -O z \
			-o "${sample_outdir}/${sample_name}.vcf.gz" "$vcf"
		bcftools index -t "${sample_outdir}/${sample_name}.vcf.gz"
		((i++))
	done

	echo -e "Finished processing: $indir.\n"
}

# Previous EGA dataset, kept for reference:
# filter_dp "EGAD00001004066" "somatic_filtered" "somatic_filtered-dp20" 20

# Example for the new cohort:
# filter_dp "EGAD50000001950" "filtered_pass-orientation-exome" "filtered_pass-orientation-exome-dp20" 20
