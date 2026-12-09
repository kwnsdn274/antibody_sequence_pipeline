"""Import pre-existing VH/VL and CDR annotations, not predict them."""
import argparse
from pathlib import Path
from common import SEQ, ANN, SEGMENTS, read, write, protein, unique_offset, main_entry

CDRS = {c: [f'CDR-{c}{i}' for i in (1,2,3)] for c in 'HL'}


def import_case(path, pdb, heavy=None, light=None, instance=None, *, scheme, sample=None):
    rows = read(path, ('Hchain','Lchain','VH','VL', *CDRS['H'], *CDRS['L']))
    if not {'PDB','PDB_ID'} & rows[0].keys():
        raise ValueError('요약 CSV에 PDB 또는 PDB_ID 헤더가 필요합니다.')
    candidates = []
    for r in rows:
        ids = {r.get(k, '').upper() for k in ('PDB','PDB_ID')} - {''}
        if len(ids) > 1:
            raise ValueError(f'PDB/PDB_ID 충돌: {sorted(ids)}')
        if pdb.upper() in ids:
            candidates.append(r)
    selected = [r for r in candidates if (heavy is None or heavy == r['Hchain'])
                and (light is None or light == r['Lchain'])
                and (instance is None or instance == r.get('INSTANCE'))]
    if len(selected) != 1:
        examples = '; '.join(f"H={r['Hchain']} L={r['Lchain']} INSTANCE={r.get('INSTANCE','')}" for r in candidates[:12])
        raise ValueError(f'{pdb}: {len(selected)}행 일치. 이 PDB의 후보: {examples or "없음"}')
    r = selected[0]
    if any(r[c].upper() in ('','NA','NONE','NAN','-') for c in ('Hchain','Lchain')) or r['Hchain'] == r['Lchain']:
        raise ValueError('서로 다른 중쇄·경쇄가 모두 있는 항목만 자동 변환할 수 있습니다.')
    sample = sample or pdb.upper()
    source = f"Summary CSV:{Path(path).name}; PDB={pdb.upper()}; H={r['Hchain']}; L={r['Lchain']}; INSTANCE={r.get('INSTANCE','')}"
    sequences, annotations = [], []
    for c, chain in [('H','heavy'),('L','light')]:
        seq = protein(r['V'+c])
        sequences.append(dict(sample_id=sample, chain=chain, region='variable', input_type='aa', frame='', sequence=seq))
        bounds = []
        start = 0
        for column in CDRS[c]:
            cdr = protein(r[column])
            at = unique_offset(seq, cdr, f'{pdb} {column}')
            if at <= start:
                raise ValueError(f'{pdb} {column}: CDR 순서가 맞지 않거나 FR 구간이 비어 있습니다.')
            bounds.extend(((start, at), (at, at+len(cdr))))
            start = at + len(cdr)
        if start >= len(seq):
            raise ValueError(f'{pdb} {chain}: FR4가 비어 있습니다.')
        bounds.append((start, len(seq)))
        for segment, (lo, hi) in zip(SEGMENTS, [(0, len(seq)), *bounds]):
            annotations.append(dict(sample_id=sample, chain=chain, scheme=scheme, segment=segment,
                start_aa=lo+1, end_aa=hi, source=source, expected_sequence=seq[lo:hi]))
    return sequences, annotations


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('summary', type=Path)
    p.add_argument('pdb_id')
    p.add_argument('output', type=Path)
    p.add_argument('--scheme', required=True, help='원자료에서 확인한 CDR 구간 기준')
    p.add_argument('--heavy-chain'); p.add_argument('--light-chain'); p.add_argument('--instance'); p.add_argument('--sample')
    a = p.parse_args()
    seq, ann = import_case(a.summary, a.pdb_id.strip(), a.heavy_chain, a.light_chain, a.instance, scheme=a.scheme.strip(), sample=(a.sample or '').strip())
    if not a.scheme.strip():
        raise ValueError('--scheme은 비워 둘 수 없습니다.')
    a.output.mkdir()
    write(a.output/'sequences.csv', SEQ, seq)
    write(a.output/'annotations.csv', ANN, ann)
    print(f'{a.output}: 서열 {len(seq)}행, 주석 {len(ann)}행')

if __name__ == '__main__':
    main_entry(main)
