"""Map annotated positions to author chain and residue identifiers."""
import argparse
from pathlib import Path
from Bio.PDB import PDBParser, MMCIFParser
from Bio.Data.PDBData import protein_letters_3to1
from common import PARTS, REG, SEGMENTS, key, protein, read, write, unique_offset, main_entry

FIELDS = ('sample_id','chain','scheme','segment','input_position','amino_acid','structure_file','pdb_chain','pdb_resseq','pdb_insertion_code')


def map_structure(rows, model, chains, sample, filename):
    if not chains or len(set(chains.values())) != len(chains):
        raise ValueError('서로 다른 구조 사슬 ID를 하나 이상 지정하세요.')
    for kind, auth in chains.items():
        selected = [r for r in rows if key(r) == (sample, kind)]
        group = {r['segment']: r for r in selected}
        if len(selected) != len(SEGMENTS) or set(group) != set(SEGMENTS) or len({r['scheme'] for r in selected}) != 1:
            raise ValueError(f'{sample}/{kind}: 정상 Stage 2 구간 8개가 필요합니다.')
        full = group['VARIABLE']
        seq = protein(full['sequence'])
        start, end = int(full['start_aa']), int(full['end_aa'])
        if not 1 <= start <= end or end-start+1 != len(seq):
            raise ValueError('가변 영역 좌표와 길이가 일치하지 않습니다.')
        cursor = start
        tags = []
        for part in PARTS:
            r = group[part]
            lo, hi = int(r['start_aa']), int(r['end_aa'])
            if lo != cursor or not lo <= hi <= end or r['sequence'] != seq[lo-start:hi-start+1]:
                raise ValueError(f'{sample}/{kind}: {part} 좌표 및 서열이 일치하지 않습니다.')
            tags.extend([part]*(hi-lo+1))
            cursor = hi+1
        if cursor != end+1:
            raise ValueError('하위 구간이 가변 영역을 완전히 덮지 않습니다.')
        if auth not in model:
            raise ValueError(f'구조 사슬 {auth!r} 없음. 후보: {[c.id for c in model]}')
        observed = []
        for residue in model[auth]:
            het, num, ins = residue.id
            if het == ' ' and not residue.is_disordered() == 2:
                letter = protein_letters_3to1.get(residue.resname, '?') if 'CA' in residue else '?'
            elif het.startswith('H_') and residue.resname == 'MSE':
                letter = '?'  # Do not silently convert a modified residue.
            elif het == ' ':
                letter = '?'  # Ambiguous residue identities stay unmatched.
            else:
                continue
            observed.append((letter,num,ins.strip()))
        at = unique_offset(''.join(r[0] for r in observed), seq, f'{sample}/{kind}, 구조 사슬 {auth}')
        for pos, (part, (letter,num,ins)) in enumerate(zip(tags, observed[at:at+len(seq)]), start):
            yield dict(zip(FIELDS, (sample,kind,full['scheme'],part,pos,letter,filename,auth,num,ins)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('regions'); p.add_argument('structure', type=Path); p.add_argument('output')
    p.add_argument('--sample', required=True); p.add_argument('--heavy-chain'); p.add_argument('--light-chain')
    a = p.parse_args()
    suffix = a.structure.suffix.lower()
    if suffix == '.pdb':
        parser = PDBParser(PERMISSIVE=False, QUIET=True)
    elif suffix in ('.cif','.mmcif'):
        parser = MMCIFParser(auth_chains=True, auth_residues=True, QUIET=True)
    else:
        raise ValueError('.pdb 또는 .cif/.mmcif 파일이 필요합니다.')
    try:
        model = next(parser.get_structure('antibody', str(a.structure)).get_models())
    except Exception as e:
        raise ValueError(f'구조 파일을 읽을 수 없습니다: {e}') from e
    rows = list(map_structure(read(a.regions, REG), model,
        {k: v for k,v in [('heavy',a.heavy_chain),('light',a.light_chain)] if v}, a.sample, a.structure.name))
    write(a.output, FIELDS, rows)
    print(f'{a.output}: {len(rows)}개 잔기')

if __name__ == '__main__':
    main_entry(main)
