#!/usr/bin/env python3
"""Run all subsetting branches for both EGA datasets.

Run without arguments to process both datasets.  Supplying arguments switches
to CLI mode; then --dataset is required.  ``tools`` defaults to every tool in
``exclusion_lib.TOOL_PATTERNS``.
"""

import argparse

from exclude_alignment import exclude_alignment
from exclude_blacklist import exclude_blacklist
from exclude_microsec import exclude_microsec


def exclude_all(dataset: str, tools: list[str] | None = None) -> None:
	if dataset == "EGAD50000001950":
		exclude_alignment(
			dataset,
			"filtered_pass-orientation-exome",
			"filtered_pass-alignment-exome",
			"filtered_pass-alignment-exome",
			tools=tools,
		)
		exclude_blacklist(
			dataset,
			"filtered_pass-orientation-exome",
			"filtered_pass-orientation-exome-blacklist",
			"filtered_pass-orientation-exome-blacklist",
			tools=tools,
		)
		exclude_blacklist(
			dataset,
			"filtered_pass-alignment-exome",
			"filtered_pass-alignment-exome-blacklist",
			"filtered_pass-alignment-exome-blacklist",
			tools=tools,
		)
		exclude_microsec(
			dataset,
			"filtered_pass-orientation-exome-blacklist",
			"filtered_pass-orientation-exome",
			"filtered_pass-orientation-exome-blacklist-micr1234",
			tools=tools,
		)
		exclude_microsec(
			dataset,
			"filtered_pass-alignment-exome-blacklist",
			"filtered_pass-orientation-exome",
			"filtered_pass-alignment-exome-blacklist-micr1234",
			tools=tools,
		)
	elif dataset == "EGAD00001004066":
		exclude_blacklist(
			dataset,
			"somatic_filtered-exome",
			"somatic_filtered-exome-blacklist",
			"somatic_filtered-exome-blacklist",
			tools=tools,
		)
		exclude_microsec(
			dataset,
			"somatic_filtered-exome-blacklist",
			"somatic_filtered-exome",
			"somatic_filtered-exome-blacklist-micr1234",
			tools=tools,
		)
	else:
		raise KeyError(f"Unknown dataset: {dataset}")


def main() -> None:
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--dataset", default=None)
	parser.add_argument("--tools", default=None, help="Comma-separated tools; default all")
	args = parser.parse_args()

	if args.dataset is None and args.tools is None:
		exclude_all("EGAD00001004066")
		exclude_all("EGAD50000001950")
		return

	if not args.dataset:
		parser.error("--dataset is required when arguments are supplied")
	tools = [t.strip() for t in args.tools.split(",")] if args.tools else None
	exclude_all(args.dataset, tools)


if __name__ == "__main__":
	main()
