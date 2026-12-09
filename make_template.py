import argparse
from pathlib import Path
from common import SEQ, ANN, CORE_SEGMENTS, write, key, main_entry


def main():
    p = argparse.ArgumentParser(description='서열 및 구간 주석 CSV 양식 만들기')
    p.add_argument('output', type=Path)
    p.add_argument('--sample', required=True)
    p.add_argument('--chain', choices=['heavy','light','both'], default='both')
    a = p.parse_args()
    chains = ('heavy','light') if a.chain == 'both' else (a.chain,)
    rows = [dict(sample_id=a.sample.strip(), chain=c) for c in chains]
    for r in rows:
        key(r)
    a.output.mkdir()
    write(a.output/'sequences.csv', SEQ, [dict(r, input_type='aa') for r in rows])
    write(a.output/'annotations.csv', ANN, [dict(r, segment=s) for r in rows for s in CORE_SEGMENTS])

if __name__ == '__main__':
    main_entry(main)
