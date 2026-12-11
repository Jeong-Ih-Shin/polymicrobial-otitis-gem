"""iDC1003에서 철과 연관된 대사물, 반응, 유전자를 추출한다.
전사체 비교에 쓸 유전자 집합을 만드는 것이 목적이다."""
import sys, pickle, re
from pathlib import Path
import pandas as pd
import cobra

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
from cp_helpers import cp_join_lumen_rxns

MODELS, DATA, RESULTS = ROOT/'models', ROOT/'data', ROOT/'results'
PAT = re.compile(r'fe2|fe3|ferri|ferro|iron|sidero|heme|haem|fe\b', re.I)

# --- 배지 쪽에서 철로 잡힌 항목 먼저 확인 ---
print('=== 배지 정의에서 철 관련 항목 ===')
for f in ['csom_lumen.pckl', 'oe_lumen.pckl']:
    with open(DATA/f, 'rb') as fh:
        d = pickle.load(fh)
    hits = {k: v for k, v in d.items() if PAT.search(k)}
    print(f'{f}: {hits}')

# --- 모델 적재 ---
cp_raw = cobra.io.read_sbml_model(str(MODELS/'cp'/'iDC1003_processed.xml'))
mapping = pd.read_csv(DATA/'id_mapping_cp.csv', index_col=0)
cp = cp_join_lumen_rxns(cp_raw.copy(), mapping)

print('\n=== 철 관련 대사물 ===')
mets = [m for m in cp.metabolites if PAT.search(m.id) or PAT.search(m.name or '')]
for m in mets:
    print(f'  {m.id:35s} | {m.name} | 반응 {len(m.reactions)}개')
print(f'총 {len(mets)}개')

print('\n=== 철 관련 반응과 유전자 ===')
rows = []
seen = set()
for m in mets:
    for r in m.reactions:
        if r.id in seen:
            continue
        seen.add(r.id)
        genes = sorted(g.id for g in r.genes)
        rows.append(dict(metabolite=m.id, reaction=r.id,
                         reaction_name=r.name,
                         gpr=r.gene_reaction_rule,
                         n_genes=len(genes), genes=';'.join(genes)))

df = pd.DataFrame(rows)
df.to_csv(RESULTS/'iron_reactions_genes.csv', index=False)
print(df[['reaction', 'n_genes', 'genes']].to_string(index=False))

iron_genes = sorted({g for s in df.genes if s for g in s.split(';')})
print(f'\n철 연관 유전자 {len(iron_genes)}개 / 모델 전체 {len(cp.genes)}개')
print(iron_genes)
pd.Series(iron_genes, name='gene').to_csv(RESULTS/'iron_genes.csv', index=False)
print(f'\nSaved: {RESULTS}/iron_reactions_genes.csv, iron_genes.csv')
