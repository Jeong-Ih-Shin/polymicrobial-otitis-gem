"""철이 각 모델 안에서 실제로 어디에 쓰이는지 본다."""
import sys, pickle, re
from pathlib import Path
import pandas as pd, cobra

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
from functions import constrain_model
from cp_helpers import cp_join_lumen_rxns

MODELS, DATA, RESULTS = ROOT/'models', ROOT/'data', ROOT/'results'
IRON = ('fe2', 'fe3', 'fe3dcit', 'pheme', 'sheme')
BACS = {'PA':'Pseudomonas_aeruginosa_NCGM2_S1',
        'SA':'Staphylococcus_aureus_subsp_aureus_USA300_FPR3757'}

def core(rid):
    return re.sub(r'\(e\)$', '', re.sub(r'^EX_(u_)?', '', rid))

def report(m, diet, prefix, label):
    mm = constrain_model(m.copy(), diet, prefix)
    sol = mm.optimize()
    print(f'\n########## {label}  (성장 {sol.objective_value:.4f}) ##########')

    # 1) 바이오매스 반응에 철 함유 대사물이 있는지
    bio = mm.reactions.get_by_id(str(mm.objective.expression).split('*')[1].split()[0]) \
          if False else [r for r in mm.reactions if r.objective_coefficient != 0][0]
    hits = [(met.id, met.name, coef) for met, coef in bio.metabolites.items()
            if re.search(r'fe2|fe3|ferri|ferro|iron|heme|haem', (met.id+' '+(met.name or '')), re.I)]
    print(f'[바이오매스 {bio.id}] 철 관련 대사물 {len(hits)}개')
    for mid, mname, coef in hits:
        print(f'    {mid:24s} {str(mname)[:40]:40s} {coef:+.6f}')

    # 2) 배지의 철 교환반응과 그 대사물을 쓰는 반응의 유량
    for k in [x for x in diet if core(x) in IRON]:
        try: rxn = mm.reactions.get_by_id(k)
        except KeyError: 
            print(f'[{k}] 모델에 없음'); continue
        met = list(rxn.metabolites)[0]
        print(f'\n[{k}] 하한 {rxn.lower_bound:g}  유량 {sol.fluxes[k]:+.6f}   대사물 {met.id} ({met.name})')
        rows = [(r.id, str(r.name)[:38], sol.fluxes[r.id]) for r in met.reactions
                if abs(sol.fluxes[r.id]) > 1e-9]
        if not rows:
            print('    이 대사물을 쓰는 반응 중 유량이 있는 것 없음')
        for rid, rname, f in sorted(rows, key=lambda t: -abs(t[2]))[:12]:
            print(f'    {f:+12.6f}  {rid:28s} {rname}')
        # 유량과 무관하게 연결된 반응 수
        print(f'    (이 대사물에 연결된 반응 총 {len(met.reactions)}개)')

with open(DATA/'csom_lumen.pckl','rb') as f: lum = pickle.load(f)
with open(DATA/'csom_agora.pckl','rb') as f: ago = pickle.load(f)

cp_raw = cobra.io.read_sbml_model(str(MODELS/'cp'/'iDC1003_processed.xml'))
mapping = pd.read_csv(DATA/'id_mapping_cp.csv', index_col=0)
cp0 = cp_join_lumen_rxns(cp_raw.copy(), mapping)
for leak in ['EX_CO2__extr','EX_Oxygen__extr']:
    try: cp0.reactions.get_by_id(leak).bounds = (0,0)
    except KeyError: pass
cp0.objective = 'e_Biomass__cyto'
cp0.solver = 'glpk'
report(cp0, lum, 'EX_u', 'CP (CSOM)')

for lab, name in BACS.items():
    b = cobra.io.read_sbml_model(str(MODELS/'agora'/f'{name}.xml'))
    report(b, ago, 'EX_', f'{lab} (CSOM)')
