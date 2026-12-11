"""(1) 철 전달의 전체 유량 수지  (2) loopless FBA  (3) 바이오매스 FVA"""
import sys, pickle, copy, re
from pathlib import Path
import pandas as pd, numpy as np, cobra
from cobra import Metabolite, Reaction
from cobra.flux_analysis import flux_variability_analysis, loopless_solution

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
from functions import constrain_model, change_ids, tune_bac_lumen_rxns
from cp_helpers import cp_join_lumen_rxns, make_joint_model_cp

MODELS, DATA, RESULTS = ROOT/'models', ROOT/'data', ROOT/'results'
CP_IRON = ['Ex_C14818__extr', 'Ex_C14819__extr']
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
cp.objective = 'e_Biomass__cyto'; cp.solver = 'glpk'

def build(env):
    with open(DATA/env['lumen'],'rb') as f: lum = pickle.load(f)
    with open(DATA/env['agora'],'rb') as f: ago = pickle.load(f)
    return lum, ago

def assemble(lum, ago, bac_name):
    bac = cobra.io.read_sbml_model(str(MODELS/'agora'/f'{bac_name}.xml'))
    bac_solo = constrain_model(bac.copy(), ago, 'EX_').optimize().objective_value or 0
    bac_j = change_ids(bac.copy())
    bac_j, lr, lm = tune_bac_lumen_rxns(bac_j, cp, Metabolite, Reaction, 'agora')
    joint = make_joint_model_cp(cp, bac_j, lr, lm, lum, copy, 'agora')
    joint = constrain_model(joint, lum, 'EX_u')
    fu_b = joint.reactions.get_by_id('e_Biomass__cyto')
    bac_b = next(r for r in joint.reactions
                 if r.id.startswith('model2_biomass') and not r.id.startswith('model2_EX_'))
    fu_b.bounds = (0.001,1000); bac_b.bounds = (0.001,1000)
    joint.objective = {fu_b:1.0, bac_b:1.0}
    return joint, fu_b, bac_b, bac_solo

def net(sol, met):
    """대사물의 순생산 상위 기여 반응"""
    return {r.id: r.metabolites[met]*sol.fluxes[r.id] for r in met.reactions}

# ===== (1) 전체 유량 수지: OE CP+PA =====
print('='*70)
print('(1) OE CP+PA 철 전달 전체 유량 수지')
print('='*70)
lum, ago = build(ENVS[1])
joint, fu_b, bac_b, bac_solo = assemble(lum, ago, PAIRS[0]['bac_model'])
cp_solo_oe = constrain_model(cp.copy(), lum, 'EX_u').optimize().objective_value

sols = {}
for tag in ['baseline','blocked']:
    with joint:
        if tag == 'blocked':
            for k in CP_IRON:
                try: joint.reactions.get_by_id(k).bounds = (0,0)
                except KeyError: pass
        sols[tag] = joint.optimize()
a, b = sols['baseline'], sols['blocked']
print(f"CP  {a.fluxes[fu_b.id]:.4f} -> {b.fluxes[fu_b.id]:.4f}")
print(f"bac {a.fluxes[bac_b.id]:.4f} -> {b.fluxes[bac_b.id]:.4f}")

print('\n--- 철 대사물에 연결된 모든 CP 반응 (대사물 기준, 정규식 아님) ---')
for mid in ['C14818__extr','C14818__cyto','C14819__extr','C14819__cyto']:
    try: met = joint.metabolites.get_by_id(mid)
    except KeyError:
        print(f'  [{mid}] 없음'); continue
    print(f'\n  [{mid}] {met.name}  연결 {len(met.reactions)}개')
    for r in sorted(met.reactions, key=lambda x: -abs(a.fluxes[x.id])):
        fa, fb = a.fluxes[r.id], b.fluxes[r.id]
        if abs(fa) > 1e-9 or abs(fb) > 1e-9:
            print(f'    기준 {fa:+11.6f}  차단 {fb:+11.6f}  {r.id}')
            print(f'        {r.reaction[:110]}')

print('\n--- 성장 변화에 기여한 상위 반응 (|Δ유량| 순, CP 측) ---')
d = [(abs(a.fluxes[r.id]-b.fluxes[r.id]), r.id, a.fluxes[r.id], b.fluxes[r.id])
     for r in joint.reactions if not r.id.startswith('model2_')]
for dd, rid, fa, fb in sorted(d, reverse=True)[:25]:
    r = joint.reactions.get_by_id(rid)
    print(f'  Δ{dd:10.5f}  기준 {fa:+11.5f}  차단 {fb:+11.5f}  {rid}')
    print(f'      {r.reaction[:110]}')

print('\n--- 양성자와 ATP 수지 (CP 세포질) ---')
for cid, lab in [('C00080__cyto','H+'), ('C00002__cyto','ATP')]:
    try: met = joint.metabolites.get_by_id(cid)
    except KeyError:
        print(f'  [{cid}] 없음'); continue
    na, nb = net(a, met), net(b, met)
    tot_a = sum(v for v in na.values() if v > 0)
    tot_b = sum(v for v in nb.values() if v > 0)
    print(f'\n  [{cid}] {lab}  총생산 기준 {tot_a:.4f} -> 차단 {tot_b:.4f}')
    diff = sorted(((abs(na[k]-nb.get(k,0)), k, na[k], nb.get(k,0)) for k in na),
                  reverse=True)[:10]
    for dd, rid, va, vb in diff:
        print(f'    Δ{dd:10.5f}  기준 {va:+11.5f}  차단 {vb:+11.5f}  {rid}')

# ===== (2) loopless FBA =====
print('\n' + '='*70)
print('(2) loopless FBA — 철 흐름이 열역학적으로 가능한가')
print('='*70)
for env in ENVS:
    lum, ago = build(env)
    for p in PAIRS:
        j, fb, bb, bs = assemble(lum, ago, p['bac_model'])
        s = j.optimize()
        try:
            ll = loopless_solution(j)
            print(f"\n{env['name']} CP+{p['bac_label']}")
            print(f"  목적함수  FBA {s.objective_value:.4f}  loopless {ll.objective_value:.4f}")
            print(f"  CP  {s.fluxes[fb.id]:.4f} -> {ll.fluxes[fb.id]:.4f}")
            print(f"  bac {s.fluxes[bb.id]:.4f} -> {ll.fluxes[bb.id]:.4f}")
            for k in CP_IRON + ['EX_u_fe2','EX_u_fe3']:
                if k in [r.id for r in j.reactions]:
                    print(f"  {k:22s} FBA {s.fluxes[k]:+.6f}  loopless {ll.fluxes[k]:+.6f}")
        except Exception as e:
            print(f"\n{env['name']} CP+{p['bac_label']}: loopless 실패 — {e}")

# ===== (3) FVA =====
print('\n' + '='*70)
print('(3) 바이오매스 FVA (최적해 100%)')
print('='*70)
rows = []
for env in ENVS:
    lum, ago = build(env)
    cp_solo = constrain_model(cp.copy(), lum, 'EX_u').optimize().objective_value
    for p in PAIRS:
        j, fb, bb, bs = assemble(lum, ago, p['bac_model'])
        s = j.optimize()
        for frac in [1.0, 0.99]:
            fva = flux_variability_analysis(j, reaction_list=[fb, bb],
                                            fraction_of_optimum=frac)
            rows.append(dict(env=env['name'], pair=f"CP+{p['bac_label']}", fraction=frac,
                cp_point=s.fluxes[fb.id], cp_min=fva.loc[fb.id,'minimum'],
                cp_max=fva.loc[fb.id,'maximum'],
                bac_point=s.fluxes[bb.id], bac_min=fva.loc[bb.id,'minimum'],
                bac_max=fva.loc[bb.id,'maximum'],
                cp_solo=cp_solo, bac_solo=bs))
fva_df = pd.DataFrame(rows)
for c, s0 in [('cp','cp_solo'), ('bac','bac_solo')]:
    for k in ['point','min','max']:
        fva_df[f'{c}_{k}_boost'] = fva_df[f'{c}_{k}'] / fva_df[s0]
fva_df.to_csv(RESULTS/'biomass_fva.csv', index=False)
print(fva_df[['env','pair','fraction','cp_min_boost','cp_point_boost','cp_max_boost',
              'bac_min_boost','bac_point_boost','bac_max_boost']].to_string(index=False))
print(f'\nSaved: {RESULTS}/biomass_fva.csv')
