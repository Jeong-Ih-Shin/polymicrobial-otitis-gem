"""Supplementary Figure S4: solo growth of each organism across the iron supply."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
RESULTS, FIGURES = ROOT/'results', ROOT/'figures'
FIGURES.mkdir(exist_ok=True)

plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 9,
    'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8,
    'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'axes.spines.top': False, 'axes.spines.right': False,
    'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.linewidth': 0.8, 'xtick.major.width': 0.8, 'ytick.major.width': 0.8,
    'savefig.dpi': 400, 'savefig.bbox': 'tight',
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

MEDIUM_FE = {'CSOM': 0.005, 'OE': 0.010}
ORG = {'CP': ('C. parapsilosis', '#B2182B'),
       'PA': ('P. aeruginosa', '#2166AC'),
       'SA': ('S. aureus', '#4D4D4D')}

df = pd.read_csv(RESULTS/'iron_depletion_rescue.csv')
df = df[df['heme'] == True]

fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), sharey=True)
for ax, env in zip(axes, ['CSOM', 'OE']):
    sub = df[df['env'] == env]
    for lab, (name, col) in ORG.items():
        g = sub[sub['organism'] == lab].sort_values('iron_fraction')
        x = g['iron_fraction'].to_numpy() * MEDIUM_FE[env]
        y = g['growth'].to_numpy()
        ax.plot(x, y, color=col, lw=1.4, marker='o', ms=2.0, mew=0, zorder=3)
        ax.annotate(name, xy=(x[-1], y[-1]), xytext=(4, 0),
                    textcoords='offset points', va='center', ha='left',
                    fontsize=9, color=col, style='italic',
                    annotation_clip=False)
    ax.set_xlim(0, MEDIUM_FE[env])
    ax.set_ylim(0, 2.05)
    ax.set_xticks([0, MEDIUM_FE[env]/2, MEDIUM_FE[env]])
    ax.set_title({'CSOM': 'Chronic suppurative otitis media',
                  'OE': 'Otitis externa'}[env], loc='left', pad=8)
axes[0].set_ylabel('Predicted solo growth rate (h$^{-1}$)')
for ax, letter in zip(axes, ['a', 'b']):
    ax.text(-0.11, 1.06, letter, transform=ax.transAxes,
            fontsize=10, fontweight='bold', va='bottom', ha='left')
fig.supxlabel('Inorganic iron uptake bound (mmol gDW$^{-1}$ h$^{-1}$)',
              fontsize=9, y=0.02)
fig.subplots_adjust(left=0.09, right=0.84, bottom=0.20, top=0.86, wspace=0.52)

out = FIGURES/'Figure_S4_solo_iron.png'
fig.savefig(out)
print('saved:', out)
from PIL import Image
im = Image.open(out)
dpi = round(im.info.get('dpi', (400,))[0], 1) or 400
print('saved width: %.2f in (target 7.2 in), %d x %d px' % (im.size[0]/dpi, *im.size))
