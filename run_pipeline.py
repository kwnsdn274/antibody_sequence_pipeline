#!/usr/bin/env python3

import argparse
import csv
import sys
from pathlib import Path

from antibody_properties import run as run_stage1
from antibody_regions import run as run_stage2
from antibody_structure import run as run_stage3


def main(argv=None):
    parser = argparse.ArgumentParser(description='Run antibody analysis stages 1 to 3.')
    parser.add_argument('input_csv', type=Path, help='Stage 1 sequence input CSV')
    parser.add_argument('annotations_csv', type=Path, help='Stage 2 region annotations CSV')
    parser.add_argument('pdb_file', type=Path, help='Stage 3 structure in legacy PDB format')
    parser.add_argument('output_dir', type=Path, help='new results directory; must not exist')
    parser.add_argument('--sample-id', required=True, help='sample to map in Stage 3')
    parser.add_argument('--heavy-chain', help='one-character PDB chain ID for the heavy chain')
    parser.add_argument('--light-chain', help='one-character PDB chain ID for the light chain')
    args = parser.parse_args(argv)

    chain_map = {}
    if args.heavy_chain:
        chain_map['heavy'] = args.heavy_chain
    if args.light_chain:
        chain_map['light'] = args.light_chain
    if not chain_map:
        parser.error('provide --heavy-chain, --light-chain, or both')
    if any(len(chain) != 1 or not chain.isalnum() for chain in chain_map.values()):
        parser.error('each PDB chain ID must be one letter or digit')
    if len(set(chain_map.values())) != len(chain_map):
        parser.error('heavy and light must use distinct PDB chain IDs')

    properties = args.output_dir / '01_properties.csv'
    regions = args.output_dir / '02_regions.csv'
    structure = args.output_dir / '03_structure_map.csv'
    step = 'Setup'
    try:
        for source in (args.input_csv, args.annotations_csv, args.pdb_file):
            if not source.is_file():
                raise FileNotFoundError(f'Input file not found: {source}')
        args.output_dir.mkdir(exist_ok=False)

        step = 'Stage 1'
        ok, errors = run_stage1(args.input_csv, properties)
        print(f'{step}: {ok} valid, {errors} error(s) -> {properties}')
        if errors:
            print(f'{step} stopped: see the status and error columns in {properties}.', file=sys.stderr)
            return 2

        step = 'Stage 2'
        ok, missing, errors = run_stage2(properties, args.annotations_csv, regions)
        print(f'{step}: {ok} segments, {missing} unannotated, {errors} error(s) -> {regions}')
        if missing or errors:
            print(f'{step} stopped: see the status and error columns in {regions}.', file=sys.stderr)
            return 2

        step = 'Stage 3'
        mapped = run_stage3(regions, args.pdb_file, args.sample_id, chain_map, structure)
        print(f'{step}: {mapped} mapped residues -> {structure}')
    except (OSError, ValueError, csv.Error) as exc:
        print(f'{step} error: {exc}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
