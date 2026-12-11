"""CP 철 차단 전후로 공유 lumen 대사물의 배분이 어떻게 바뀌는지 본다.
균의 성장 감소가 철 처리 비용이 아니라 공유 영양소 재배분 때문인지 확인한다."""
import sys, pickle, copy
from pathlib import Path
import pandas as pd, cobra
from cobra import Metabolite, Reaction

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
from functions import constrain_model, change_ids, tune_bac_lumen_rxns
from cp_helpers import cp_join_lumen_rxns, make_joint_model_cp

MODELS, DATA, RESULTS = ROOT/'models', ROOT/'data', ROOT/'results'
CP_IRON = ['Ex_C14818__extr', 'Ex_C14819__extr']
ENVS = [{'name':'CSOM','lumen':'csom_lumen.pckl','agora':'csom_agora.pckl'},
        {'name':'OE',  'lumen':'oe_lumen.pckl',  'agora':'oe_agora.pckl'}]

cp_raw = cobra.io.read_sbml_model(str(MODELS/'cp'/'iDC1003_processed.xml'))
mapping = pd.read_csv(DATA/'id_mapping_cp.csv', index_col=0)
cp = cp_join_lumen_rxns(cp_raw.copy(), mapping)
for leak in ['EX_CO2__extr','EX_Oxygen__extr']:
    try: cp.reactions.get_by_id(leak).bounds = (0,0)
    except KeyError: pass
cp.objective = 'e_Biomass__cyto'; cp.solver = 'glpk'

rows = []
for env in ENVS:
    with open(DATA/env['lumen'],'rb') as f: lum = pickle.load(f)
    with open(DATA/env['agora'],'rb') as f: ago = pickle.load(f)
    bac = cobra.io.read_sbml_model(str(MODELS/'agora'/'Pseudomonas_aeruginosa_NCGM2_S1.xml'))
    bac_solo = constrain_model(bac.copy(), ago, 'EX_').optimize().objective_value or 0
    cp_solo = constrain_model(cp.copy(), lum, 'EX_u').optimize().objective_value or 0

    bac_j = change_ids(bac.copy())
    bac_j, lr, lm = tune_bac_lumen_rxns(bac_j, cp, Metabolite, Reaction, 'agora')
    joint = make_joint_model_cp(cp, bac_j, lr, lm, lum, copy, 'agora')
    joint = constrain_model(joint, lum, 'EX_u')
    fu_b = joint.reactions.get_by_id('e_Biomass__cyto')
    bb = next(r for r in joint.reactions
              if r.id.startswith('model2_biomass') and not r.id.startswith('model2_EX_'))
    fu_b.bounds = (0.001,1000); bb.bounds = (0.001,1000)
    joint.objective = {fu_b:1.0, bb:1.0}

    sols = {}
    for tag in ['baseline','blocked']:
        with joint:
            if tag == 'blocked':
                for k in CP_IRON:
                    try: joint.reactions.get_by_id(k).bounds = (0,0)
                    except KeyError: pass
            sols[tag] = joint.optimize()
    a, b = sols['baseline'], sols['blocked']

    print('='*72)
    print(f"{env['name']} CP+PA   CP {a.fluxes[fu_b.id]:.4f} -> {b.fluxes[fu_b.id]:.4f}"
          f"   bac {a.fluxes[bb.id]:.4f} -> {b.fluxes[bb.id]:.4f}")
    print('='*72)

    groups = {
      '배지에서 lumen으로': [r.id for r in joint.reactions if r.id.startswith('EX_u_')],
      'CP와 lumen 사이'   : [r.id for r in joint.reactions
                             if r.id.startswith('Ex_') and r.id.endswith('__extr')],
      '세균과 lumen 사이' : [r.id for r in joint.reactions if r.id.startswith('model2_EX_')],
    }
    for label, ids in groups.items():
        d = sorted(((abs(a.fluxes[i]-b.fluxes[i]), i) for i in ids), reverse=True)
        print(f'\n--- {label} (|Δ| 상위 15) ---')
        for dd, i in d[:15]:
            if dd < 1e-7: break
            print(f'  Δ{dd:10.4f}   기준 {a.fluxes[i]:+11.4f}   차단 {b.fluxes[i]:+11.4f}   {i}')
        tot_a = sum(-a.fluxes[i] for i in ids if a.fluxes[i] < 0)
        tot_b = sum(-b.fluxes[i] for i in ids if b.fluxes[i] < 0)
        print(f'  총 흡수량 합계: 기준 {tot_a:.4f}  차단 {tot_b:.4f}')
        for i in ids:
            if abs(a.fluxes[i]-b.fluxes[i]) > 1e-7:
                rows.append(dict(env=env['name'], group=label, reaction=i,
                                 baseline=a.fluxes[i], blocked=b.fluxes[i],
                                 delta=a.fluxes[i]-b.fluxes[i]))

pd.DataFrame(rows).to_csv(RESULTS/'shared_nutrient_partition.csv', index=False)
print(f'\nSaved: {RESULTS}/shared_nutrient_partition.csv')
