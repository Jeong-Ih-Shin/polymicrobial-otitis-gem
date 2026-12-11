"""OE CP+PA에서 철 전달의 반응 수준 기전과 NADPH 비용을 특정한다."""
import sys, pickle, copy, re
from pathlib import Path
import pandas as pd, cobra
from cobra import Metabolite, Reaction

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
from functions import constrain_model, change_ids, tune_bac_lumen_rxns
from cp_helpers import cp_join_lumen_rxns, make_joint_model_cp

MODELS, DATA, RESULTS = ROOT/'models', ROOT/'data', ROOT/'results'
CP_IRON = ['Ex_C14818__extr', 'Ex_C14819__extr']
CP_PAT  = re.compile(r'C14818|C14819|R09541|R00092|R00078|R00310', re.I)

with open(DATA/'oe_lumen.pckl','rb') as f: lum = pickle.load(f)
with open(DATA/'oe_agora.pckl','rb') as f: ago = pickle.load(f)

cp_raw = cobra.io.read_sbml_model(str(MODELS/'cp'/'iDC1003_processed.xml'))
mapping = pd.read_csv(DATA/'id_mapping_cp.csv', index_col=0)
cp = cp_join_lumen_rxns(cp_raw.copy(), mapping)
for leak in ['EX_CO2__extr','EX_Oxygen__extr']:
    try: cp.reactions.get_by_id(leak).bounds = (0,0)
    except KeyError: pass
cp.objective = 'e_Biomass__cyto'; cp.solver = 'glpk'

bac = cobra.io.read_sbml_model(str(MODELS/'agora'/'Pseudomonas_aeruginosa_NCGM2_S1.xml'))
bac_j = change_ids(bac.copy())
bac_j, lr, lm = tune_bac_lumen_rxns(bac_j, cp, Metabolite, Reaction, 'agora')
joint = make_joint_model_cp(cp, bac_j, lr, lm, lum, copy, 'agora')
joint = constrain_model(joint, lum, 'EX_u')
fu_b = joint.reactions.get_by_id('e_Biomass__cyto')
bac_b = next(r for r in joint.reactions
             if r.id.startswith('model2_biomass') and not r.id.startswith('model2_EX_'))
fu_b.bounds = (0.001,1000); bac_b.bounds = (0.001,1000)
joint.objective = {fu_b:1.0, bac_b:1.0}

sols = {}
for tag in ['baseline','CP_iron_blocked']:
    with joint:
        if tag == 'CP_iron_blocked':
            for k in CP_IRON:
                try: joint.reactions.get_by_id(k).bounds = (0,0)
                except KeyError: pass
        sols[tag] = joint.optimize()

print('=== CP 측 철 관련 반응 (OE, CP+PA) ===')
ids = [r.id for r in joint.reactions if CP_PAT.search(r.id) and not r.id.startswith('model2_')]
for rid in sorted(ids):
    a, b = sols['baseline'].fluxes[rid], sols['CP_iron_blocked'].fluxes[rid]
    if abs(a) > 1e-9 or abs(b) > 1e-9:
        r = joint.reactions.get_by_id(rid)
        print(f'  기준 {a:+10.6f}  차단 {b:+10.6f}   {rid}')
        print(f'                                     {r.reaction[:100]}')
        if r.gene_reaction_rule:
            print(f'                                     GPR: {r.gene_reaction_rule[:100]}')

print('\n=== NADPH 생산/소비 상위 반응 (CP 세포질) ===')
for cid, lab in [('C00005','NADPH'), ('C00006','NADP+')]:
    mets = [m for m in joint.metabolites if m.id.startswith(cid) and '__cyto' in m.id
            and not m.id.startswith('model2_')]
    for met in mets:
        print(f'\n [{met.id}] {lab}')
        rows = []
        for r in met.reactions:
            a, b = sols['baseline'].fluxes[r.id], sols['CP_iron_blocked'].fluxes[r.id]
            coef = r.metabolites[met]
            rows.append((abs(coef*(a-b)), r.id, coef*a, coef*b))
        for d, rid, a, b in sorted(rows, reverse=True)[:8]:
            print(f'   순생산 기준 {a:+10.6f}  차단 {b:+10.6f}  차이 {a-b:+10.6f}  {rid}')

print('\n=== PA와 SA의 철 수송 반응 목록 ===')
for lab, name in [('PA','Pseudomonas_aeruginosa_NCGM2_S1'),
                  ('SA','Staphylococcus_aureus_subsp_aureus_USA300_FPR3757')]:
    b = cobra.io.read_sbml_model(str(MODELS/'agora'/f'{name}.xml'))
    hits = [r for r in b.reactions
            if re.search(r'^(FE|HEME)', r.id) or re.search(r'fe2|fe3|heme', r.id, re.I)]
    print(f'\n [{lab}] {len(hits)}개')
    for r in sorted(hits, key=lambda x: x.id):
        print(f'   {r.id:18s} {r.reaction[:80]}')
