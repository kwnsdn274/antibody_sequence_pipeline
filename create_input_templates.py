#!/usr/bin/env python3

import argparse
import csv
import sys
from pathlib import Path

from antibody_properties import REQUIRED as SEQUENCE_REQUIRED
from antibody_regions import ANNOTATION_FIELDS, REGIONS

SEQUENCE_FIELDS = (*SEQUENCE_REQUIRED[:-1], 'frame', SEQUENCE_REQUIRED[-1])
ANNOTATION_FIELDS_WITH_CHECK = (*ANNOTATION_FIELDS, 'expected_sequence')


def write_template(path, fields, rows):
    with path.open('x', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description='Create blank input templates for the three-stage pipeline.')
    parser.add_argument('output_dir', type=Path, help='new directory for the two template CSVs')
    parser.add_argument('--sample-id', required=True, help='sample ID to prefill in both CSVs')
    parser.add_argument('--chains', choices=('both', 'heavy', 'light'), default='both')
    args = parser.parse_args(argv)
    sample = args.sample_id.strip()
    if not sample:
        parser.error('--sample-id must not be blank')
    chains = ('heavy', 'light') if args.chains == 'both' else (args.chains,)
    sequence_path = args.output_dir / 'sequences.csv'
    annotation_path = args.output_dir / 'annotations.csv'
    try:
        args.output_dir.mkdir(exist_ok=False)
        sequence_rows = (dict(sample_id=sample, chain=chain) for chain in chains)
        annotation_rows = (dict(sample_id=sample, chain=chain, segment=region) for chain in chains for region in REGIONS)
        write_template(sequence_path, SEQUENCE_FIELDS, sequence_rows)
        write_template(annotation_path, ANNOTATION_FIELDS_WITH_CHECK, annotation_rows)
    except OSError as exc:
        print(f'Error: {exc}', file=sys.stderr)
        return 1
    print(f'Created {sequence_path} and {annotation_path}. Fill in the blank input fields before analysis.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
