"""무기철을 0까지 낮추고 헴 유무에 따른 단독 성장을 본다.
Ding et al. 2011 (PLoS ONE 6:e28151) Figure 4A의 BPS/hemin 실험에 대응한다."""
import sys, pickle, re
from pathlib import Path
import numpy as np, pandas as pd
import cobra

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
from functions import constrain_model
from cp_helpers import cp_join_lumen_rxns

MODELS, DATA, RESULTS = ROOT/'models', ROOT/'data', ROOT/'results'
INORG = ('fe2', 'fe3', 'fe3dcit')
HEME  = ('pheme', 'sheme')
N = 21

ENVS = [{'name':'CSOM','lumen':'csom_lumen.pckl','agora':'csom_agora.pckl'},
        {'name':'OE',  'lumen':'oe_lumen.pckl',  'agora':'oe_agora.pckl'}]
BACS = {'PA':'Pseudomonas_aeruginosa_NCGM2_S1',
        'SA':'Staphylococcus_aureus_subsp_aureus_USA300_FPR3757'}

def keys_for(diet, names):
    out = []
    for k in diet:
        core = re.sub(r'\(e\)$', '', re.sub(r'^EX_(u_)?', '', k))
        if core in names:
            out.append(k)
    return out

# --- 모델은 한 번만 읽는다 ---
print('모델 적재...')
cp_raw = cobra.io.read_sbml_model(str(MODELS/'cp'/'iDC1003_processed.xml'))
mapping = pd.read_csv(DATA/'id_mapping_cp.csv', index_col=0)
cp0 = cp_join_lumen_rxns(cp_raw.copy(), mapping)
for leak in ['EX_CO2__extr','EX_Oxygen__extr']:
    try: cp0.reactions.get_by_id(leak).bounds = (0,0)
    except KeyError: pass
cp0.objective = 'e_Biomass__cyto'
cp0.solver = 'glpk'
bac0 = {lab: cobra.io.read_sbml_model(str(MODELS/'agora'/f'{n}.xml'))
        for lab, n in BACS.items()}

def scan(model, diet, prefix, env, org, rows):
    """배지를 한 번 적용한 뒤 철 경계만 바꿔가며 성장을 본다."""
    m = constrain_model(model.copy(), diet, prefix)
    ik, hk = keys_for(diet, INORG), keys_for(diet, HEME)
    for heme_on in (True, False):
        for frac in np.linspace(1.0, 0.0, N):
            with m:
                for k in ik:
                    try: m.reactions.get_by_id(k).lower_bound = diet[k] * frac
                    except KeyError: pass
                if not heme_on:
                    for k in hk:
                        try: m.reactions.get_by_id(k).lower_bound = 0.0
                        except KeyError: pass
                g = m.slim_optimize()
            rows.append(dict(env=env, organism=org, heme=heme_on,
                             iron_fraction=round(float(frac), 3),
                             growth=0.0 if g is None or np.isnan(g) else float(g)))

rows = []
for env in ENVS:
    with open(DATA/env['lumen'],'rb') as f: lum = pickle.load(f)
    with open(DATA/env['agora'],'rb') as f: ago = pickle.load(f)
    print(f'  {env["name"]} ...')
    scan(cp0, lum, 'EX_u', env['name'], 'CP', rows)
    for lab, b in bac0.items():
        scan(b, ago, 'EX_', env['name'], lab, rows)

df = pd.DataFrame(rows)
df.to_csv(RESULTS/'iron_depletion_rescue.csv', index=False)

print('\n=== 무기철 0에서의 성장 (무기철 정상 + 헴 있음 = 기준) ===')
for (env, org), g in df.groupby(['env','organism'], sort=False):
    base = g[(g.iron_fraction==1.0) & (g.heme)].growth.iloc[0]
    z_h  = g[(g.iron_fraction==0.0) & (g.heme)].growth.iloc[0]
    z_nh = g[(g.iron_fraction==0.0) & (~g.heme)].growth.iloc[0]
    f = lambda v: f'{v:.4f} ({100*v/base:5.1f}%)' if base > 0 else f'{v:.4f}'
    print(f'{env:5s} {org}: 기준 {base:.4f} | 철0+헴 {f(z_h)} | 철0+헴차단 {f(z_nh)}')
print(f'\nSaved: {RESULTS}/iron_depletion_rescue.csv')
