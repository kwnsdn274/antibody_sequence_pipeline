#!/usr/bin/env python3
"""Stage 2: extract antibody regions from supplied, reference-based annotations."""
import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

AA = set('ACDEFGHIKLMNPQRSTVWY')
PARTS = ('FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4')
REGIONS = ('VARIABLE',) + PARTS
STAGE1_FIELDS = ('sample_id', 'chain', 'region', 'aa_sequence', 'length_aa', 'status', 'error')
ANNOTATION_FIELDS = ('sample_id', 'chain', 'scheme', 'segment', 'start_aa', 'end_aa', 'source')
OUTPUT = ('sample_id', 'chain', 'input_region', 'scheme', 'segment', 'start_aa',
          'end_aa', 'length_aa', 'sequence', 'source', 'status', 'error')


def read_table(path, required):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, strict=True)
        names = reader.fieldnames or []
        missing = set(required) - set(names)
        if missing:
            raise ValueError(f'{path.name}: missing columns: {", ".join(sorted(missing))}')
        if len(names) != len(set(names)):
            raise ValueError(f'{path.name}: duplicate columns')
        rows = []
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f'{path.name}, line {reader.line_num}: wrong number of fields')
            rows.append({key: value.strip() for key, value in row.items()})
    return rows


def identity(row):
    return row['sample_id'], row['chain'].lower()


def base_row(sequence_row):
    sample, chain = identity(sequence_row)
    return dict(sample_id=sample, chain=chain, input_region=sequence_row.get('region', ''))


def extract_regions(sequence_row, annotations):
    """Return eight rows in biological order, or raise ValueError; no partial output."""
    meta = base_row(sequence_row)
    sequence = sequence_row['aa_sequence']
    if not sequence or set(sequence) - AA or str(len(sequence)) != sequence_row['length_aa']:
        raise ValueError('Stage 1 amino acid sequence or length is invalid.')
    bounds = {}
    schemes = set()
    for entry in annotations:
        name = entry['segment'].upper()
        if name not in REGIONS or name in bounds:
            raise ValueError(f'Invalid or duplicate segment: {name!r}.')
        if not entry['scheme'] or not entry['source']:
            raise ValueError('Each annotation needs a scheme and source.')
        schemes.add(entry['scheme'])
        values = (entry['start_aa'], entry['end_aa'])
        if not all(re.fullmatch(r'[1-9][0-9]*', v) for v in values):
            raise ValueError(f'{name}: start_aa and end_aa must be positive integers.')
        start, end = map(int, values)
        if not 1 <= start <= end <= len(sequence):
            raise ValueError(f'{name}: coordinates {start}–{end} outside 1–{len(sequence)} or inverted.')
        segment_seq = sequence[start - 1:end]
        expected = entry.get('expected_sequence', '').upper()
        if expected and expected != segment_seq:
            raise ValueError(f'{name}: extracted sequence does not match expected_sequence.')
        bounds[name] = start, end, segment_seq, entry['source']
    missing = [name for name in REGIONS if name not in bounds]
    if missing:
        raise ValueError('Missing segments: ' + ', '.join(missing) + '.')
    if len(schemes) != 1:
        raise ValueError('A chain must use one annotation scheme throughout.')
    var_start, var_end = bounds['VARIABLE'][:2]
    if meta['input_region'] == 'variable' and (var_start, var_end) != (1, len(sequence)):
        raise ValueError('For input region=variable, VARIABLE must span the whole input sequence.')
    next_start = var_start
    for name in PARTS:
        start, end = bounds[name][:2]
        if start != next_start:
            raise ValueError(f'{name}: expected start {next_start}, got {start} (gap, overlap, or wrong order).')
        next_start = end + 1
    if next_start != var_end + 1:
        raise ValueError('FR4 must finish at the end of VARIABLE.')
    scheme = next(iter(schemes))
    return [dict(meta, scheme=scheme, segment=name, start_aa=start, end_aa=end,
                 length_aa=len(fragment), sequence=fragment, source=source, status='ok')
            for name in REGIONS for start, end, fragment, source in (bounds[name],)]


def make_report(sequence_rows, annotation_rows):
    groups = defaultdict(list)
    for row in annotation_rows:
        key = identity(row)
        if not key[0] or key[1] not in ('heavy', 'light'):
            raise ValueError('Annotation keys require sample_id and chain=heavy or light.')
        groups[key].append(row)
    seen = set()
    output = []
    for row in sequence_rows:
        key = identity(row)
        if key in seen:
            raise ValueError(f'Duplicate Stage 1 key {key!r}; use a unique sample_id per antibody and run each chain once.')
        seen.add(key)
        meta = base_row(row)
        if row['status'] != 'ok':
            output.append(dict(meta, status='error', error='Stage 1: ' + (row['error'] or row['status'])))
        elif key not in groups:
            output.append(dict(meta, status='unannotated', error='No supplied annotation for this sample_id and chain.'))
        else:
            try:
                output.extend(extract_regions(row, groups[key]))
            except ValueError as exc:
                output.append(dict(meta, status='error', error=str(exc)))
    for sample, chain in sorted(groups.keys() - seen):
        output.append(dict(sample_id=sample, chain=chain, status='error',
                           error='Annotation has no matching Stage 1 row.'))
    return output


def run(stage1, annotation_file, destination):
    sequences = read_table(stage1, STAGE1_FIELDS)
    annotations = read_table(annotation_file, ANNOTATION_FIELDS)
    if not sequences:
        raise ValueError('No Stage 1 rows to process.')
    report = make_report(sequences, annotations)
    with destination.open('x', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, OUTPUT)
        writer.writeheader()
        writer.writerows(report)
    return tuple(sum(r['status'] == status for r in report) for status in ('ok', 'unannotated', 'error'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage1_csv', type=Path)
    parser.add_argument('annotations_csv', type=Path)
    parser.add_argument('output_csv', type=Path, help='new file; existing files are not overwritten')
    args = parser.parse_args()
    try:
        ok, missing, errors = run(args.stage1_csv, args.annotations_csv, args.output_csv)
    except (OSError, ValueError, csv.Error) as exc:
        print(f'Error: {exc}', file=sys.stderr)
        return 1
    print(f'Wrote {args.output_csv}: {ok} segment row(s), {missing} unannotated, {errors} error(s).')
    return 2 if missing or errors else 0


if __name__ == '__main__':
    sys.exit(main())
