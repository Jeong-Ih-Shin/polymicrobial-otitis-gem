"""CP에서 Fe2+가 들어와 Fe3+로 나가는 경로를 추적한다."""
import sys, pickle
from pathlib import Path
import pandas as pd, cobra

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
from functions import constrain_model
from cp_helpers import cp_join_lumen_rxns
MODELS, DATA = ROOT/'models', ROOT/'data'

with open(DATA/'csom_lumen.pckl','rb') as f: lum = pickle.load(f)
cp_raw = cobra.io.read_sbml_model(str(MODELS/'cp'/'iDC1003_processed.xml'))
mapping = pd.read_csv(DATA/'id_mapping_cp.csv', index_col=0)
m = cp_join_lumen_rxns(cp_raw.copy(), mapping)
for leak in ['EX_CO2__extr','EX_Oxygen__extr']:
    try: m.reactions.get_by_id(leak).bounds = (0,0)
    except KeyError: pass
m.objective = 'e_Biomass__cyto'; m.solver = 'glpk'
mm = constrain_model(m.copy(), lum, 'EX_u')
sol = mm.optimize()

for cid in ['C14818', 'C14819', 'C00032']:
    print(f'\n########## {cid} ##########')
    mets = [x for x in mm.metabolites if x.id.startswith(cid)]
    if not mets: print('  이 대사물 없음'); continue
    for met in mets:
        print(f'  [{met.id}] {met.name}  연결 반응 {len(met.reactions)}개')
        for r in met.reactions:
            f = sol.fluxes[r.id]
            mark = '*' if abs(f) > 1e-9 else ' '
            print(f'   {mark}{f:+12.6f}  {r.id:26s} {r.reaction[:70]}')
            if r.gene_reaction_rule:
                print(f'                 GPR: {r.gene_reaction_rule[:90]}')

# 철 교환을 모두 막으면 성장이 바뀌는지 (순환이면 안 바뀜)
with mm:
    for k in ['EX_u_fe2','EX_u_fe3']:
        try: mm.reactions.get_by_id(k).bounds = (0,0)
        except KeyError: pass
    print(f'\n철 교환 양방향 차단 시 성장: {mm.slim_optimize():.4f}  (기준 {sol.objective_value:.4f})')
