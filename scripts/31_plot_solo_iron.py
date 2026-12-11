"""각 균의 단독 성장이 철 가용성에 어떻게 반응하는지 그린다.
세 균 중 P. aeruginosa만 이 범위에서 철 제한을 받는다는 것을 보인다."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
import style  # noqa: F401
RESULTS, FIGS = ROOT / 'results', ROOT / 'figures'
FIGS.mkdir(exist_ok=True)

CP, PA, SA = '#2A9D8F', '#3B7EA1', '#B3472F'
MEDIUM_IRON = {'CSOM': 0.005, 'OE': 0.010}

df = pd.read_csv(RESULTS / 'axis_scan_iron.csv')
df['iron'] = df.axis_value_lumen.abs()

fig, axes = plt.subplots(1, 2, figsize=(7.09, 3.0), sharey=True)

for ax, env in zip(axes, ['CSOM', 'OE']):
    sub = df[df.base_env == env]
    cp = sub[sub.pair == 'CP+PA'].sort_values('iron')
    pa = sub[sub.pair == 'CP+PA'].sort_values('iron')
    sa = sub[sub.pair == 'CP+SA'].sort_values('iron')

    ax.plot(cp.iron, cp.cp_solo,  '-', color=CP, lw=2.0)
    ax.plot(pa.iron, pa.bac_solo, '-', color=PA, lw=2.0)
    ax.plot(sa.iron, sa.bac_solo, '-', color=SA, lw=2.0)

    ax.axvline(MEDIUM_IRON[env], color='#555555', lw=0.9)
    ax.annotate(f'{env} medium', xy=(MEDIUM_IRON[env], ax.get_ylim()[1]),
                xytext=(3, -2), textcoords='offset points',
                fontsize=6.4, fontweight='bold', va='top')

    for lab, g, col in [('CP', cp.cp_solo, CP), ('PA', pa.bac_solo, PA),
                        ('SA', sa.bac_solo, SA)]:
        d = g.max() - g.min()
        ax.annotate(f'{lab}  \u0394 = {d:.4f}', xy=(sub.iron.min(), g.iloc[0]),
                    xytext=(2, 5), textcoords='offset points',
                    fontsize=6.2, color=col, fontweight='bold')

    ax.set_xlabel('Inorganic iron uptake bound\n'
                  '(mmol gDW$^{-1}$ h$^{-1}$)', fontsize=7)
    ax.tick_params(labelsize=6.5)
    ax.spines[['top', 'right']].set_visible(False)

axes[0].set_ylabel('Predicted solo growth rate (h$^{-1}$)', fontsize=7.5)
for ax, letter in zip(axes, 'ab'):
    ax.text(-0.14, 1.05, letter, transform=ax.transAxes,
            fontsize=11, fontweight='bold', va='bottom')

handles = [Line2D([], [], color=CP, lw=2.0, label='$\\it{C.\\ parapsilosis}$'),
           Line2D([], [], color=PA, lw=2.0, label='$\\it{P.\\ aeruginosa}$'),
           Line2D([], [], color=SA, lw=2.0, label='$\\it{S.\\ aureus}$'),
           Line2D([], [], color='#555555', lw=0.9,
                  label='Iron bound assigned to the medium')]
fig.legend(handles=handles, loc='lower center', ncol=4, frameon=False,
           fontsize=6.6, bbox_to_anchor=(0.5, -0.06))
fig.tight_layout(rect=[0, 0.06, 1, 1])
for ext in ('png', 'pdf'):
    fig.savefig(FIGS / f'Figure_solo_iron.{ext}', dpi=300, bbox_inches='tight')
print('Saved:', FIGS / 'Figure_solo_iron.png')

print('\n=== 철 범위에서의 단독 성장 변동 ===')
for env in ['CSOM', 'OE']:
    sub = df[df.base_env == env]
    cp = sub[sub.pair == 'CP+PA']
    pa = sub[sub.pair == 'CP+PA']
    sa = sub[sub.pair == 'CP+SA']
    print(f'{env}: CP {cp.cp_solo.max()-cp.cp_solo.min():.4f}  '
          f'PA {pa.bac_solo.max()-pa.bac_solo.min():.4f}  '
          f'SA {sa.bac_solo.max()-sa.bac_solo.min():.4f}')
