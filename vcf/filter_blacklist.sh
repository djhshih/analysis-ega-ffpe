#!/bin/bash
# Remove variants in blacklist regions, compress, and index.
# Usage: filter_blacklist.sh [dataset variant_set out_variant_set] [blacklist]
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/.." && pwd)"

blacklist_filter_vcf() {
	local dataset="$1"
	local variant_set="$2"
	local out_variant_set="$3"
	local blacklist_path="${4:-${repo_root}/data/blacklists/master_blacklist.bed.gz}"

	local indir="${repo_root}/vcf/${dataset}/${variant_set}"
	local outdir="${repo_root}/vcf/${dataset}/${out_variant_set}"

	echo -e "Dataset: ${dataset}"
	echo -e "Filtering using blacklist: $(realpath "$blacklist_path")"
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
		bcftools view -T ^"$blacklist_path" -O z \
			-o "${sample_outdir}/${sample_name}.vcf.gz" "$vcf"
		bcftools index -t "${sample_outdir}/${sample_name}.vcf.gz"
		((i++))
	done

	echo -e "Finished processing: $indir.\n"
}

# Previous EGA dataset, kept for reference:
# blacklist_filter_vcf "EGAD00001004066" "somatic_filtered-exome" "somatic_filtered-exome-blacklist"

# New EGA lung cohort: both subsetting branches.
blacklist_filter_vcf "EGAD50000001950" "filtered_pass-orientation-exome" "filtered_pass-orientation-exome-blacklist"
blacklist_filter_vcf "EGAD50000001950" "filtered_pass-alignment-exome" "filtered_pass-alignment-exome-blacklist"
