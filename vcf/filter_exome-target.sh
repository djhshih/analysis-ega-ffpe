#!/bin/bash
# Restrict VCFs to exome target regions.
# Usage: filter_exome-target.sh <dataset> <variant_set> <out_variant_set> [exome_bed]
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/.." && pwd)"

filter_vcf() {
	if [[ $# -lt 3 ]]; then
		echo "Usage: filter_vcf <dataset> <variant_set> <out_variant_set> [exome_bed]" >&2
		return 1
	fi

	local dataset="$1"
	local variant_set="$2"
	local out_variant_set="$3"
	local exome_bed_path="${4:-${repo_root}/data/regions/sureselect-hs-human-all-exon-v8_hg38_regions_200bp-pad.bed}"

	local indir="${repo_root}/vcf/${dataset}/${variant_set}"
	local outdir="${repo_root}/vcf/${dataset}/${out_variant_set}"

	echo -e "Dataset: ${dataset}"
	echo -e "Filtering using exome target bed: $(realpath "$exome_bed_path")"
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
		bcftools view -T "$exome_bed_path" -O z \
			-o "${sample_outdir}/${sample_name}.vcf.gz" "$vcf"
		bcftools index -t "${sample_outdir}/${sample_name}.vcf.gz"
		((i++))
	done

	echo -e "Finished processing: $indir.\n"
}

# Previous EGA dataset, kept for reference:
# filter_vcf "EGAD00001004066" "somatic_filtered" "somatic_filtered-exome" \
# 	"${repo_root}/data/regions/sureselect-all-exon-v5_hg38_regions_200bp-pad.bed"

# EGAD50000001950 is already Mutect2/exome-targeted, so this script is normally
# not needed for that cohort.
