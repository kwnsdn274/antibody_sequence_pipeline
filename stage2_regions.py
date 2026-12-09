"""Extract and validate previously annotated regions."""
import argparse
from collections import defaultdict
from common import ANN, CORE_SEGMENTS, SEGMENTS, REG, read, write, key, protein, main_entry


def extract(properties, annotations):
    seqs, groups = {}, defaultdict(dict)
    for r in properties:
        k = key(r)
        if k in seqs:
            raise ValueError(f'중복 서열: {k}')
        seqs[k] = r
    for r in annotations:
        k, s = key(r), r['segment']
        if k not in seqs or s not in SEGMENTS or s in groups[k]:
            raise ValueError(f'대응 서열 없음, 잘못된 구간 또는 중복: {k} {s}')
        groups[k][s] = r
    # A subset of the Stage 1 chains can be annotated deliberately.
    for k, group in groups.items():
        try:
            missing = set(CORE_SEGMENTS) - group.keys()
            if missing:
                raise ValueError(f'누락 구간: {sorted(missing)}')
            if len({r['scheme'] for r in group.values()}) != 1 or any(not r['scheme'] or not r['source'] for r in group.values()):
                raise ValueError('사슬마다 하나의 동일한 scheme과 모든 행의 source가 필요합니다.')
            seq = protein(seqs[k]['aa_sequence'])
            variable = group['VARIABLE']
            core = [(int(group[s]['start_aa']), int(group[s]['end_aa'])) for s in CORE_SEGMENTS]
            (lo, hi), (a, b), (c, d), (e, f) = core
            if not 1 <= lo < a <= b + 1 < c <= d + 1 < e <= f < hi <= len(seq):
                raise ValueError('VARIABLE 안에서 CDR은 순서대로 놓여야 하며 각 FR은 한 잔기 이상이어야 합니다.')
            for s, bounds in zip(('FR1', 'FR2', 'FR3', 'FR4'),
                                 ((lo, a-1), (b+1, c-1), (d+1, e-1), (f+1, hi))):
                if s not in group:
                    start, end = bounds
                    group[s] = dict(variable, segment=s, start_aa=start, end_aa=end,
                                    expected_sequence='', source=f"{variable['source']}; FR inferred from coordinates")
            intervals = []
            for s in SEGMENTS:
                r = group[s]
                lo, hi = int(r['start_aa']), int(r['end_aa'])
                if not 1 <= lo <= hi <= len(seq):
                    raise ValueError(f'{s} 좌표가 서열 범위를 벗어났습니다.')
                portion = seq[lo-1:hi]
                if r.get('expected_sequence') and protein(r['expected_sequence']) != portion:
                    raise ValueError(f'{s} 대조 서열이 일치하지 않습니다.')
                intervals.append((lo, hi, portion))
            v, *parts = intervals
            if v[0] != parts[0][0] or v[1] != parts[-1][1] or any(a[1]+1 != b[0] for a,b in zip(parts, parts[1:])):
                raise ValueError('FR/CDR 구간은 가변 영역을 빈틈이나 겹침 없이 순서대로 덮어야 합니다.')
            for s, (lo, hi, portion) in zip(SEGMENTS, intervals):
                r = group[s]
                yield dict(zip(REG, (*k, seqs[k]['region'], r['scheme'], s, lo, hi, hi-lo+1, portion, r['source'])))
        except ValueError as e:
            raise ValueError(f'{k}: {e}') from e


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('properties'); p.add_argument('annotations'); p.add_argument('output')
    a = p.parse_args()
    rows = list(extract(read(a.properties, ('sample_id','chain','region','aa_sequence')), read(a.annotations, ANN[:-1])))
    write(a.output, REG, rows)
    print(f'{a.output}: {len(rows)}개 구간')

if __name__ == '__main__':
    main_entry(main)
