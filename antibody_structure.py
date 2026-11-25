#!/usr/bin/env python3
"""Stage 3: map annotated antibody residues to an existing PDB structure."""
import argparse
import csv
import sys
from pathlib import Path

from antibody_regions import OUTPUT as REGION_FIELDS, PARTS, read_table

AA3 = dict(zip('ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),
               'ACDEFGHIKLMNPQRSTVWY'))
FIELDS = ('sample_id', 'chain', 'scheme', 'segment', 'annotation_source',
          'input_position', 'amino_acid', 'structure_file', 'pdb_chain',
          'pdb_resseq', 'pdb_insertion_code')


def read_ca(pdb, chains):
    """Collect one observed residue per C-alpha key from the first model."""
    result = {chain: {} for chain in chains}
    with pdb.open(encoding='ascii') as stream:
        for line in stream:
            record = line[:6].strip()
            if record in ('ENDMDL', 'END'):
                break
            if record != 'ATOM' or line[12:16].strip() != 'CA':
                continue
            chain = line[21:22]
            if chain not in result:
                continue
            if len(line.rstrip('\r\n')) < 54:
                raise ValueError(f'Incomplete C-alpha record in PDB chain {chain!r}.')
            try:
                key = (int(line[22:26]), line[26].strip())
            except ValueError as exc:
                raise ValueError(f'Invalid residue number in PDB chain {chain!r}.') from exc
            aa = AA3.get(line[17:20].strip(), 'X')
            previous = result[chain].setdefault(key, aa)
            if previous != aa:
                raise ValueError(f'Conflicting residue identities at PDB chain {chain}, residue {key}.')
    return result


def span(row):
    start, end = int(row['start_aa']), int(row['end_aa'])
    if not (1 <= start <= end and end - start + 1 == len(row['sequence']) == int(row['length_aa'])):
        raise ValueError(f"Inconsistent coordinates for {row['chain']} {row['segment']}.")
    return start, end


def build_mapping(regions, pdb, sample, chain_map):
    if not chain_map or set(chain_map) - {'heavy', 'light'} or any(len(c) != 1 or not c.isalnum() for c in chain_map.values()):
        raise ValueError('Supply at least one single-character alphanumeric PDB chain ID.')
    if len(set(chain_map.values())) != len(chain_map):
        raise ValueError('Heavy and light must use distinct PDB chains.')
    records = read_table(regions, REGION_FIELDS)
    observed = read_ca(pdb, chain_map.values())
    output = []
    for role, chain in chain_map.items():
        rows = [row for row in records if row['sample_id'] == sample and row['chain'] == role]
        by_name = {row['segment']: row for row in rows}
        if (len(rows) != 8 or set(by_name) != {'VARIABLE', *PARTS}
                or any(row['status'] != 'ok' for row in rows)):
            raise ValueError(f'{sample}/{role}: eight valid Stage 2 rows are required.')
        variable = by_name['VARIABLE']
        first, last = span(variable)
        sequence = variable['sequence']
        keys = list(observed[chain])
        pdb_seq = ''.join(observed[chain].values())
        offset = pdb_seq.find(sequence)
        if offset < 0:
            raise ValueError(f'{sample}/{role}: no exact VARIABLE match in observed PDB chain {chain}; check the chain, sequence, or missing residues.')
        if pdb_seq.find(sequence, offset + 1) >= 0:
            raise ValueError(f'{sample}/{role}: more than one VARIABLE match in PDB chain {chain}.')
        next_start = first
        for part in PARTS:
            row = by_name[part]
            start, end = span(row)
            if (start != next_start or end > last or row['scheme'] != variable['scheme']
                    or row['sequence'] != sequence[start-first:end-first+1]):
                raise ValueError(f'{sample}/{role}: {part} is inconsistent with VARIABLE.')
            next_start = end + 1
            for position in range(start, end + 1):
                index = position - first
                resseq, insertion = keys[offset + index]
                output.append(dict(sample_id=sample, chain=role, scheme=row['scheme'], segment=part,
                                   annotation_source=row['source'], input_position=position,
                                   amino_acid=sequence[index], structure_file=pdb.name, pdb_chain=chain,
                                   pdb_resseq=resseq, pdb_insertion_code=insertion))
        if next_start != last + 1:
            raise ValueError(f'{sample}/{role}: segments do not cover VARIABLE.')
    return output


def run(regions, pdb, sample, chain_map, out):
    rows = build_mapping(regions, pdb, sample, chain_map)
    with out.open('x', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('regions_csv', type=Path)
    p.add_argument('pdb_file', type=Path)
    p.add_argument('output_csv', type=Path)
    p.add_argument('--sample-id', required=True)
    p.add_argument('--heavy-chain', help='PDB chain ID for the heavy chain')
    p.add_argument('--light-chain', help='PDB chain ID for the light chain')
    a = p.parse_args()
    chain_map = {role: chain for role, chain in [('heavy', a.heavy_chain), ('light', a.light_chain)] if chain}
    try:
        count = run(a.regions_csv, a.pdb_file, a.sample_id, chain_map, a.output_csv)
    except (OSError, ValueError, csv.Error) as exc:
        print(f'Error: {exc}', file=sys.stderr)
        return 1
    print(f'Wrote {a.output_csv}: {count} mapped residues.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
