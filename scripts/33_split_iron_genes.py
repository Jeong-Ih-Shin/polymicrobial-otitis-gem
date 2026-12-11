"""철 관련 유전자를 흡수 쪽과 보조인자 쪽으로 나눈다."""
import sys, re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / 'results'

df = pd.read_csv(RESULTS / 'iron_reactions_genes.csv')
df['genes'] = df.genes.fillna('')

INORGANIC = re.compile(r'^(C14818|C14819|fe2_u|fe3_u)')   # Fe2+, Fe3+
COFACTOR  = re.compile(r'^(C00999|C00996|C00125|C00126|C00032|C00748|C2215)')

df['group'] = df.metabolite.apply(
    lambda m: 'uptake' if INORGANIC.match(m)
    else ('cofactor' if COFACTOR.match(m) else 'other'))

# 저신뢰 GPR (한 반응에 유전자 10개 이상)
df['low_conf'] = df.n_genes >= 10

print('=== 반응 분류 ===')
print(df.groupby(['group', 'low_conf']).size())

sets = {}
for grp in ['uptake', 'cofactor']:
    sub = df[(df.group == grp) & (~df.low_conf)]
    g = sorted({x for s in sub.genes if s for x in s.split(';')})
    sets[grp] = g
    print(f'\n{grp}: 반응 {len(sub)}개, 유전자 {len(g)}개')
    print(' ', g)

both = sorted(set(sets['uptake']) & set(sets['cofactor']))
print(f'\n양쪽에 모두 속한 유전자 {len(both)}개:', both)

rows = []
for grp, g in sets.items():
    for x in g:
        rows.append(dict(gene=x, group=grp,
                         shared=(x in both)))
out = pd.DataFrame(rows).sort_values(['group', 'gene'])
out.to_csv(RESULTS / 'iron_gene_sets.csv', index=False)
print(f'\nSaved: {RESULTS}/iron_gene_sets.csv')

lc = sorted({x for s in df[df.low_conf].genes if s for x in s.split(';')})
print(f'\n저신뢰 GPR에만 있는 유전자 {len([x for x in lc if x not in sets["uptake"] and x not in sets["cofactor"]])}개 (제외 대상)')
