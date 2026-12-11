"""공동배양 모델에서 CP의 공허한 철 흐름이 세균 성장과 상호작용 분류에 영향을 주는지 본다.
01_simulate.py와 동일한 조립과 목적함수(동일 가중치)를 쓴다."""
import sys, pickle, copy, re
from pathlib import Path
import pandas as pd, cobra
from cobra import Metabolite, Reaction

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
from functions import constrain_model, change_ids, tune_bac_lumen_rxns
from cp_helpers import cp_join_lumen_rxns, make_joint_model_cp

MODELS, DATA, RESULTS = ROOT/'models', ROOT/'data', ROOT/'results'
PAT = re.compile(r'fe2|fe3|C14818|C14819|pheme|sheme', re.I)
CP_IRON = ['Ex_C14818__extr', 'Ex_C14819__extr']   # CP <-> lumen

ENVS = [{'name':'CSOM','lumen':'csom_lumen.pckl','agora':'csom_agora.pckl'},
        {'name':'OE',  'lumen':'oe_lumen.pckl',  'agora':'oe_agora.pckl'}]
PAIRS = [{'bac_label':'PA','bac_model':'Pseudomonas_aeruginosa_NCGM2_S1'},
         {'bac_label':'SA','bac_model':'Staphylococcus_aureus_subsp_aureus_USA300_FPR3757'}]

cp_raw = cobra.io.read_sbml_model(str(MODELS/'cp'/'iDC1003_processed.xml'))
mapping = pd.read_csv(DATA/'id_mapping_cp.csv', index_col=0)
cp = cp_join_lumen_rxns(cp_raw.copy(), mapping)
for leak in ['EX_CO2__extr','EX_Oxygen__extr']:
    try: cp.reactions.get_by_id(leak).bounds = (0,0)
    except KeyError: pass
cp.objective = 'e_Biomass__cyto'
cp.solver = 'glpk'

def mode(cb, bb, tol=0.02):
    f = 'up' if cb > 1+tol else ('down' if cb < 1-tol else 'flat')
    g = 'up' if bb > 1+tol else ('down' if bb < 1-tol else 'flat')
    table = {('up','up'):'Mutualism', ('up','down'):'Parasitism (CP+/bac-)',
             ('down','up'):'Parasitism (CP-/bac+)', ('down','down'):'Competition',
             ('up','flat'):'Commensalism (CP+)', ('flat','up'):'Commensalism (bac+)',
             ('down','flat'):'Amensalism (CP-)', ('flat','down'):'Amensalism (bac-)',
             ('flat','flat'):'Neutralism'}
    return table[(f,g)]

rows, flux_rows = [], []
for env in ENVS:
    with open(DATA/env['lumen'],'rb') as f: diet_lumen = pickle.load(f)
    with open(DATA/env['agora'],'rb') as f: diet_agora = pickle.load(f)

    cp_solo = constrain_model(cp.copy(), diet_lumen, 'EX_u').optimize().objective_value or 0
    # CP 단독에서 철을 막아도 성장이 같은지 재확인
    cps = constrain_model(cp.copy(), diet_lumen, 'EX_u')
    for k in CP_IRON:
        try: cps.reactions.get_by_id(k).bounds = (0,0)
        except KeyError: pass
    cp_solo_noFe = cps.slim_optimize()
    print(f'\n=== {env["name"]} ===  CP solo {cp_solo:.4f} | CP solo 철차단 {cp_solo_noFe:.4f}')

    for p in PAIRS:
        bac = cobra.io.read_sbml_model(str(MODELS/'agora'/f'{p["bac_model"]}.xml'))
        bac_solo = constrain_model(bac.copy(), diet_agora, 'EX_').optimize().objective_value or 0
        bac_j = change_ids(bac.copy())
        bac_j, lumen_rxns, lumen_mets = tune_bac_lumen_rxns(bac_j, cp, Metabolite, Reaction, 'agora')
        joint = make_joint_model_cp(cp, bac_j, lumen_rxns, lumen_mets, diet_lumen, copy, 'agora')
        joint = constrain_model(joint, diet_lumen, 'EX_u')

        fu_b = joint.reactions.get_by_id('e_Biomass__cyto')
        bac_b = next(r for r in joint.reactions
                     if r.id.startswith('model2_biomass') and not r.id.startswith('model2_EX_'))
        fu_b.bounds = (0.001, 1000); bac_b.bounds = (0.001, 1000)
        joint.objective = {fu_b: 1.0, bac_b: 1.0}

        iron_rxns = [r.id for r in joint.reactions if PAT.search(r.id)]

        for tag in ['baseline', 'CP_iron_blocked']:
            with joint:
                if tag == 'CP_iron_blocked':
                    for k in CP_IRON:
                        try: joint.reactions.get_by_id(k).bounds = (0,0)
                        except KeyError: pass
                sol = joint.optimize()
                cpf, bcf = sol.fluxes[fu_b.id], sol.fluxes[bac_b.id]
                cb = cpf/cp_solo if cp_solo else 0
                bb = bcf/bac_solo if bac_solo else 0
                rows.append(dict(env=env['name'], pair=f'CP+{p["bac_label"]}', case=tag,
                                 cp=cpf, bac=bcf, cp_boost=cb, bac_boost=bb, mode=mode(cb,bb)))
                if tag == 'baseline':
                    for rid in iron_rxns:
                        if abs(sol.fluxes[rid]) > 1e-9:
                            flux_rows.append(dict(env=env['name'], pair=f'CP+{p["bac_label"]}',
                                                  reaction=rid, flux=sol.fluxes[rid]))

df = pd.DataFrame(rows)
df.to_csv(RESULTS/'joint_iron_competition.csv', index=False)
pd.DataFrame(flux_rows).to_csv(RESULTS/'joint_iron_fluxes.csv', index=False)

print('\n=== 공유 철 교환 유량 (기준 조건) ===')
print(pd.DataFrame(flux_rows).to_string(index=False))
print('\n=== CP 철 차단 전후 ===')
print(df[['env','pair','case','cp','bac','cp_boost','bac_boost','mode']].to_string(index=False))
print(f'\nSaved: {RESULTS}/joint_iron_competition.csv, joint_iron_fluxes.csv')
