"""Create an auditable CDR table and optional sequence-position plots."""
import argparse
from collections import defaultdict
from pathlib import Path
from common import PARTS, REG, SEGMENTS, key, protein, read, write, main_entry

COLORS = {'CDR1':'#1751D0', 'CDR2':'#E2661E', 'CDR3':'#0E9E8F', 'FR':'#CDD3E0'}


def collect(paths):
    groups = defaultdict(dict)
    for path in paths:
        for r in read(path, REG):
            k, s = key(r), r['segment']
            if s not in SEGMENTS or s in groups[k]:
                raise ValueError(f'{path}: 잘못된 구간 또는 중복된 표본 ID/사슬/구간: {k} {s}')
            groups[k][s] = r
    schemes = {r['scheme'] for group in groups.values() for r in group.values()}
    if len(schemes) != 1 or '' in schemes:
        raise ValueError('비교에는 하나의 동일한 주석 기준이 필요합니다.')
    for k, group in groups.items():
        if set(group) != set(SEGMENTS) or len({r['input_region'] for r in group.values()}) != 1:
            raise ValueError(f'{k}: Stage 2의 완전한 구간 8행이 필요합니다.')
        full = group['VARIABLE']
        cursor = int(full['start_aa'])
        for s in SEGMENTS:
            r = group[s]
            lo, hi = int(r['start_aa']), int(r['end_aa'])
            if not 1 <= lo <= hi or hi-lo+1 != int(r['length_aa']) or hi-lo+1 != len(protein(r['sequence'])):
                raise ValueError(f'{k} {s}: 좌표와 길이가 다릅니다.')
            if s != 'VARIABLE':
                if lo != cursor:
                    raise ValueError(f'{k} {s}: 구간에 겹침이나 빈틈이 있습니다.')
                cursor = hi+1
        if cursor != int(full['end_aa'])+1 or ''.join(group[s]['sequence'] for s in PARTS) != full['sequence']:
            raise ValueError(f'{k}: 구간과 가변 영역의 위치 또는 서열이 다릅니다.')
    return dict(sorted(groups.items()))


def plot(groups, output):
    import matplotlib
    matplotlib.use('Agg')
    import koreanize_matplotlib  # Optional chart dependency, supports Korean sample labels.
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    items = list(groups.items())
    max_len = max(int(g['VARIABLE']['length_aa']) for g in groups.values())
    for page, start in enumerate(range(0,len(items),20),1):
        chunk = items[start:start+20]
        with plt.rc_context({'text.color':'#1E2433','axes.labelcolor':'#505A74','xtick.color':'#505A74',
                             'ytick.color':'#505A74','text.parse_math':False}):
            fig, ax = plt.subplots(figsize=(10, max(3.3, 2.2+0.34*len(chunk))), facecolor='#FDFDFF', layout='constrained')
            ax.set_facecolor('#FDFDFF')
            for y, (k, g) in enumerate(chunk):
                origin = int(g['VARIABLE']['start_aa'])
                for s in PARTS:
                    r = g[s]
                    ax.barh(y, int(r['length_aa']), left=int(r['start_aa'])-origin, height=.57, color=COLORS.get(s,COLORS['FR']))
            ax.set_yticks(range(len(chunk)), [f'{s[:42]} · {c}' for (s,c),_ in chunk])
            ax.invert_yaxis(); ax.set_xlim(0,max_len)
            ax.set_xlabel('Residues from variable-domain start (aa)')
            ax.set_title(f'Antibody variable domains · {chunk[0][1]["VARIABLE"]["scheme"]}', loc='left', fontweight='bold')
            ax.spines[['top','right','left']].set_visible(False)
            ax.spines['bottom'].set_color('#CDD3E0')
            ax.tick_params(axis='y', length=0)
            ax.legend(handles=[Patch(color=v,label=k) for k,v in COLORS.items()], frameon=False, ncol=4, loc='lower left', bbox_to_anchor=(0,1.09))
            fig.savefig(output/f'regions_{page:02}.png', dpi=160)
            plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path); p.add_argument('regions', nargs='+'); p.add_argument('--table-only', action='store_true')
    a = p.parse_args()
    groups = collect(a.regions)
    a.output.mkdir()
    write(a.output/'cdr_comparison.csv', REG, (g[s] for g in groups.values() for s in ('CDR1','CDR2','CDR3')))
    if not a.table_only:
        plot(groups,a.output)
    print(f'{a.output}: {len(groups)}개 사슬의 CDR 비교')

if __name__ == '__main__':
    main_entry(main)
