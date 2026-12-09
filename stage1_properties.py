"""Compute properties of each input chain or fragment."""
import argparse
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from common import SEQ, AA, read, write, key, protein, main_entry

FIELDS = (*SEQ[:3], 'aa_sequence','length_aa','mass_da','theoretical_pi','gravy', *(f'count_{a}' for a in sorted(AA)))


def analyze(rows):
    seen = set()
    for n, r in enumerate(rows, 2):
        try:
            k = key(r)
            if k in seen:
                raise ValueError(f'중복 사슬 {k}')
            seen.add(k)
            if r['region'] not in ('variable','full','fragment'):
                raise ValueError('region은 variable, full, fragment 중 하나입니다.')
            if r['input_type'] == 'aa' and not r['frame']:
                aa = protein(r['sequence'])
            elif r['input_type'] == 'dna' and r['frame'] in ('1','2','3'):
                dna = ''.join(r['sequence'].split()).upper()
                if set(dna) - set('ACGT'):
                    raise ValueError('DNA는 A/C/G/T만 지원합니다.')
                dna = dna[int(r['frame'])-1:]
                if not dna or len(dna) % 3:
                    raise ValueError('frame 적용 뒤 코딩 서열 길이는 3의 배수여야 합니다.')
                aa = protein(str(Seq(dna).translate(table=1)).removesuffix('*'))
            else:
                raise ValueError('aa는 frame을 비우고, dna는 frame 1~3을 지정하세요.')
            model = ProteinAnalysis(aa)
            counts = model.count_amino_acids()
            yield dict(zip(FIELDS, (*k, r['region'], aa, len(aa), f'{model.molecular_weight():.3f}',
                f'{model.isoelectric_point():.3f}', f'{model.gravy():.3f}', *(counts[a] for a in sorted(AA)))))
        except ValueError as e:
            raise ValueError(f'서열 CSV {n}번째 줄 부근 ({r["sample_id"]}/{r["chain"]}): {e}') from e


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sequences'); p.add_argument('output')
    a = p.parse_args()
    rows = list(analyze(read(a.sequences, SEQ)))
    write(a.output, FIELDS, rows)
    print(f'{a.output}: {len(rows)}개 사슬')

if __name__ == '__main__':
    main_entry(main)
