#!/usr/bin/env python3
"""Create SOBDetector batch scripts.

Run without arguments to create scripts for both datasets using their exome
filtered base variant sets.  Supplying arguments switches to CLI mode; then
both --dataset and --variant-set are required.
"""

import argparse

import create_scripts_lib as lib


def create_sobdetector_scripts(dataset: str, variant_set: str):
    return lib.create_filtering_scripts(dataset, variant_set, models=["sobdetector"])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", default=None)
    parser.add_argument("--variant-set", default=None)
    args = parser.parse_args()

    if args.dataset is None and args.variant_set is None:
        create_sobdetector_scripts("EGAD00001004066", "somatic_filtered-exome")
        create_sobdetector_scripts("EGAD50000001950", "filtered_pass-orientation-exome")
        return

    if not args.dataset or not args.variant_set:
        parser.error("--dataset and --variant-set are required when arguments are supplied")
    create_sobdetector_scripts(args.dataset, args.variant_set)


if __name__ == "__main__":
    main()
