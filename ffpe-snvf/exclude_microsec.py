#!/usr/bin/env python3
"""MicroSEC artifact subset: remove variants flagged by msec_filter_1234.

Run without arguments to subset all MicroSEC branches for both datasets.
Supplying arguments switches to CLI mode; then --dataset, --source,
--microsec, and --output are required.
"""

import argparse

from exclusion_lib import anti_join_microsec


def exclude_microsec(
	dataset: str,
	source_variant_set: str,
	microsec_variant_set: str,
	output_variant_set: str,
	tools: list[str] | None = None,
	msec_filter_col: str = "msec_filter_1234",
):
	return anti_join_microsec(
		dataset=dataset,
		source_variant_set=source_variant_set,
		microsec_variant_set=microsec_variant_set,
		output_variant_set=output_variant_set,
		tools=tools,
		msec_filter_col=msec_filter_col,
		summary_name="micr-exclusion",
	)


def main() -> None:
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--dataset", default=None)
	parser.add_argument("--source", default=None)
	parser.add_argument("--microsec", default=None)
	parser.add_argument("--output", default=None)
	parser.add_argument("--tools", default=None, help="Comma-separated tools; default all")
	parser.add_argument("--filter-col", default="msec_filter_1234")
	args = parser.parse_args()

	if args.dataset is None and args.source is None and args.microsec is None and args.output is None:
		exclude_microsec(
			"EGAD00001004066",
			"somatic_filtered-exome-blacklist",
			"somatic_filtered-exome",
			"somatic_filtered-exome-blacklist-micr1234",
		)
		exclude_microsec(
			"EGAD50000001950",
			"filtered_pass-orientation-exome-blacklist",
			"filtered_pass-orientation-exome",
			"filtered_pass-orientation-exome-blacklist-micr1234",
		)
		exclude_microsec(
			"EGAD50000001950",
			"filtered_pass-alignment-exome-blacklist",
			"filtered_pass-orientation-exome",
			"filtered_pass-alignment-exome-blacklist-micr1234",
		)
		return

	if not args.dataset or not args.source or not args.microsec or not args.output:
		parser.error("--dataset, --source, --microsec, and --output are required when arguments are supplied")
	tools = [t.strip() for t in args.tools.split(",")] if args.tools else None
	exclude_microsec(args.dataset, args.source, args.microsec, args.output, tools, args.filter_col)


if __name__ == "__main__":
	main()
