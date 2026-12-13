#!/usr/bin/env python3
"""Create all artifact-filter batch scripts.

Run without arguments to create scripts for both datasets using their exome
filtered base variant sets.  Supplying arguments switches to CLI mode; then
both --dataset and --variant-set are required.
"""

import argparse

from create_mobsnvf_scripts import create_mobsnvf_scripts
from create_vafsnvf_scripts import create_vafsnvf_scripts
from create_sobdetector_scripts import create_sobdetector_scripts
from create_ideafix_scripts import create_ideafix_scripts
from create_ffpolish_scripts import create_ffpolish_scripts
from create_fifa_scripts import create_fifa_scripts
from create_gatk_fbob_scripts import create_gatk_fbob_scripts
from create_deepsomatic_scripts import create_deepsomatic_scripts
from create_firevat_scripts import create_firevat_scripts
from create_ffperase_scripts import create_ffperase_scripts

ALL_CREATORS = [
	create_mobsnvf_scripts,
	create_vafsnvf_scripts,
	create_sobdetector_scripts,
	create_ideafix_scripts,
	create_ffpolish_scripts,
	create_fifa_scripts,
	create_gatk_fbob_scripts,
	create_deepsomatic_scripts,
	create_firevat_scripts,
	create_ffperase_scripts,
]


def create_all_scripts(dataset: str, variant_set: str):
	for creator in ALL_CREATORS:
		creator(dataset, variant_set)


def main() -> None:
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--dataset", action="append", default=None)
	parser.add_argument("--variant-set", default=None)
	args = parser.parse_args()

	if args.dataset is None and args.variant_set is None:
		create_all_scripts("EGAD00001004066", "somatic_filtered-exome")
		create_all_scripts("EGAD50000001950", "filtered_pass-orientation-exome")
		return

	if not args.dataset or not args.variant_set:
		parser.error("--dataset and --variant-set are required when arguments are supplied")
	for dataset in args.dataset:
		create_all_scripts(dataset, args.variant_set)


if __name__ == "__main__":
	main()
