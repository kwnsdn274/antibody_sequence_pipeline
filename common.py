"""Shared CSV contract and command-line error handling."""
import csv
import sys
from pathlib import Path

SEQ = ('sample_id', 'chain', 'region', 'input_type', 'frame', 'sequence')
ANN = ('sample_id', 'chain', 'scheme', 'segment', 'start_aa', 'end_aa', 'source', 'expected_sequence')
PARTS = ('FR1','CDR1','FR2','CDR2','FR3','CDR3','FR4')
SEGMENTS = ('VARIABLE', *PARTS)
CORE_SEGMENTS = ('VARIABLE', 'CDR1', 'CDR2', 'CDR3')
REG = ('sample_id','chain','input_region','scheme','segment','start_aa','end_aa','length_aa','sequence','source')
AA = frozenset('ACDEFGHIKLMNPQRSTVWY')


def read(path, required=()):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, strict=True)
        headers = reader.fieldnames or []
        if len(set(headers)) != len(headers):
            raise ValueError(f'{path}: 중복 헤더')
        missing = set(required) - set(headers)
        if missing:
            raise ValueError(f'{path}: 누락된 열: {", ".join(sorted(missing))}')
        rows = []
        for r in reader:
            if None in r or None in r.values():
                raise ValueError(f'{path}:{reader.line_num}: 열 개수가 헤더와 다릅니다.')
            rows.append({k: v.strip() for k, v in r.items()})
    if not rows:
        raise ValueError(f'{path}: 데이터 행이 없습니다.')
    return rows


def write(path, fields, rows):
    # Validate internal row schemas before creating the destination.
    rows = list(rows)
    if any(set(r) - set(fields) for r in rows):
        raise ValueError(f'{path}: 출력 행에 정의되지 않은 열이 있습니다.')
    with Path(path).open('x', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def key(row):
    sample, chain = row['sample_id'], row['chain']
    if not sample or chain not in ('heavy', 'light'):
        raise ValueError('sample_id는 필수이며 chain은 heavy 또는 light여야 합니다.')
    return sample, chain


def protein(text):
    value = ''.join(text.split()).upper()
    if not value or set(value) - AA:
        raise ValueError('표준 아미노산 20종으로 된 비어 있지 않은 서열이 필요합니다.')
    return value


def unique_offset(haystack, needle, label):
    pos = haystack.find(needle)
    if pos == -1 or haystack.find(needle, pos + 1) != -1:
        raise ValueError(f'{label}: 서열이 정확히 한 번 일치하지 않습니다.')
    return pos


def main_entry(main):
    try:
        main()
    except (ValueError, OSError, csv.Error, ImportError) as ex:
        print(f'오류: {ex}', file=sys.stderr)
        raise SystemExit(2) from None
