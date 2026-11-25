#!/usr/bin/env python3
"""Stage 1: compute sequence-derived properties for one input chain per row."""
import argparse
import csv
import math
import sys
from pathlib import Path

AA = 'ACDEFGHIKLMNPQRSTVWY'
# Approximate average masses of free amino acids in daltons.
MASS = dict(zip(AA, (89.09,121.16,133.10,147.13,165.19,75.07,155.16,131.17,146.19,131.17,149.21,132.12,115.13,146.15,174.20,105.09,119.12,117.15,204.23,181.19)))
WATER = 18.0153
# Kyte–Doolittle hydropathy scale.
HYDRO = dict(zip(AA, (1.8,2.5,-3.5,-3.5,2.8,-0.4,-3.2,4.5,-3.9,3.8,1.9,-3.5,-1.6,-3.5,-4.5,-0.8,-0.7,4.2,-0.9,-1.3)))
# Standard genetic code, codons ordered T,C,A,G at each position.
CODON = dict(zip((a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
                 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
# Fixed illustrative pKa values; no structural or local environment corrections.
POS_PKA = {'K': 10.5, 'R': 12.5, 'H': 6.0}
NEG_PKA = {'D': 3.9, 'E': 4.1, 'C': 8.3, 'Y': 10.1}
N_TERM_PKA = 8.0
C_TERM_PKA = 3.1
REQUIRED = ('sample_id', 'chain', 'region', 'input_type', 'sequence')
OUTPUT = ('sample_id', 'chain', 'region', 'input_type', 'frame', 'aa_sequence',
          'length_aa', 'theoretical_mass_da', 'theoretical_pi', 'gravy', 'status', 'error') + tuple(f'count_{a}' for a in AA)


def translate(sequence, frame):
    invalid = set(sequence) - set('ACGT')
    if invalid:
        raise ValueError('DNA must contain only A/C/G/T; invalid: ' + ''.join(sorted(invalid)))
    if frame not in ('1', '2', '3'):
        raise ValueError('DNA requires frame 1, 2, or 3 (forward strand).')
    coding = sequence[int(frame)-1:]
    if not coding or len(coding) % 3:
        raise ValueError('The sequence after the frame offset must contain complete codons.')
    protein = ''.join(CODON[coding[i:i+3]] for i in range(0, len(coding), 3))
    if protein.endswith('*'):
        protein = protein[:-1]
    if '*' in protein:
        raise ValueError('Internal stop codon; verify the reading frame and input.')
    return protein


def net_charge(count, ph):
    positive = 1 / (1 + 10**(ph-N_TERM_PKA))
    negative = 1 / (1 + 10**(C_TERM_PKA-ph))
    positive += sum(count[a] / (1 + 10**(ph-pka)) for a, pka in POS_PKA.items())
    negative += sum(count[a] / (1 + 10**(pka-ph)) for a, pka in NEG_PKA.items())
    return positive - negative


def estimate_pi(count):
    lo, hi = 0.0, 14.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if net_charge(count, mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def analyze(row):
    result = {key: (row.get(key) or '').strip() for key in OUTPUT[:5]}
    result['chain'] = result['chain'].lower()
    result['region'] = result['region'].lower()
    result['input_type'] = result['input_type'].lower()
    try:
        if None in row or any(row.get(key) is None for key in REQUIRED):
            raise ValueError('CSV row does not match its header.')
        if not result['sample_id']:
            raise ValueError('sample_id must not be empty.')
        if result['chain'] not in ('heavy', 'light', 'unknown'):
            raise ValueError('chain must be heavy, light, or unknown.')
        if result['region'] not in ('full', 'variable', 'fragment', 'unknown'):
            raise ValueError('region must be full, variable, fragment, or unknown.')
        seq = ''.join(row['sequence'].split()).upper()
        if result['input_type'] == 'dna':
            seq = translate(seq, result['frame'])
        elif result['input_type'] == 'aa':
            if result['frame']:
                raise ValueError('frame must be blank for amino acid input.')
        else:
            raise ValueError('input_type must be aa or dna.')
        if not seq:
            raise ValueError('Amino acid sequence is empty.')
        invalid = set(seq) - set(AA)
        if invalid:
            raise ValueError('Unsupported amino acid characters: ' + ''.join(sorted(invalid)))
        count = {a: seq.count(a) for a in AA}
        n = len(seq)
        mass = math.fsum(count[a] * MASS[a] for a in AA) - (n - 1) * WATER
        gravy = math.fsum(count[a] * HYDRO[a] for a in AA) / n
        result.update(aa_sequence=seq, length_aa=n, theoretical_mass_da=f'{mass:.2f}',
                      theoretical_pi=f'{estimate_pi(count):.2f}', gravy=f'{gravy:.3f}',
                      status='ok', error='')
        result.update({f'count_{a}': count[a] for a in AA})
    except ValueError as exc:
        result.update(status='error', error=str(exc))
    return result


def run(source, destination):
    if source.resolve() == destination.resolve() or (destination.exists() and source.samefile(destination)):
        raise ValueError('Input and output must be different files.')
    with source.open(encoding='utf-8-sig', newline='') as file:
        reader = csv.DictReader(file, strict=True)
        fields = reader.fieldnames or []
        missing = set(REQUIRED) - set(fields)
        if missing:
            raise ValueError('Missing input columns: ' + ', '.join(sorted(missing)))
        if len(fields) != len(set(fields)):
            raise ValueError('Input contains duplicate column names.')
        rows = [analyze(row) for row in reader]
    if not rows:
        raise ValueError('No input rows found.')
    with destination.open('x', encoding='utf-8-sig', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=OUTPUT)
        writer.writeheader()
        writer.writerows(rows)
    return sum(row['status'] == 'ok' for row in rows), sum(row['status'] == 'error' for row in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_csv', type=Path)
    parser.add_argument('output_csv', type=Path, help='new file; existing files are not overwritten')
    args = parser.parse_args()
    try:
        ok, errors = run(args.input_csv, args.output_csv)
    except (OSError, ValueError, csv.Error) as exc:
        print(f'Error: {exc}', file=sys.stderr)
        return 1
    print(f'Wrote {args.output_csv}: {ok} valid, {errors} invalid row(s).')
    return 2 if errors else 0


if __name__ == '__main__':
    sys.exit(main())
