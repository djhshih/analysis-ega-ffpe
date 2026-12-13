#!/usr/bin/env python3
"""Alignment-artifact subset: keep variants in the alignment-clean VCF set.

Run without arguments to subset both datasets where an alignment branch
exists.  Supplying arguments switches to CLI mode; then --dataset, --source,
--target, and --output are required.
"""

import argparse

from exclusion_lib import semi_join_models


def exclude_alignment(
	dataset: str,
	source_variant_set: str,
	target_variant_set: str,
	output_variant_set: str,
	tools: list[str] | None = None,
):
	return semi_join_models(
		dataset=dataset,
		source_variant_set=source_variant_set,
		target_variant_set=target_variant_set,
		output_variant_set=output_variant_set,
		tools=tools,
		summary_name="alignment-exclusion",
	)


def main() -> None:
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--dataset", default=None)
	parser.add_argument("--source", default=None)
	parser.add_argument("--target", default=None)
	parser.add_argument("--output", default=None)
	parser.add_argument("--tools", default=None, help="Comma-separated tools; default all")
	args = parser.parse_args()

	if args.dataset is None and args.source is None and args.target is None and args.output is None:
		# EGAD00001004066 has no filtered_pass-alignment-exome VCF set.
		exclude_alignment(
			"EGAD50000001950",
			"filtered_pass-orientation-exome",
			"filtered_pass-alignment-exome",
			"filtered_pass-alignment-exome",
		)
		return

	if not args.dataset or not args.source or not args.target or not args.output:
		parser.error("--dataset, --source, --target, and --output are required when arguments are supplied")
	tools = [t.strip() for t in args.tools.split(",")] if args.tools else None
	exclude_alignment(args.dataset, args.source, args.target, args.output, tools)


if __name__ == "__main__":
	main()
