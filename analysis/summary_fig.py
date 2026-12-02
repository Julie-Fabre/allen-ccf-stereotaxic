"""Figure: coronal and horizontal tilt relative to the Allen CCF along AP."""
import json, numpy as np, config
from plot_style import plt, COL, panel
V = json.load(open('avg_profile.json')); b = np.array(V['b'])
R = [json.load(open(f'pax_smooth_{p}.json')) for p in [132, 134, 136, 138, 140]]
pb = np.array([x[0] for x in R[0]['prof']]); C = np.array([[x[1] for x in r['prof']] for r in R]); H = np.array([[x[2] for x in r['prof']] for r in R])
def sm(x, y, s=0.75):
    x, y = np.array(x), np.array(y); return np.array([np.sum(np.exp(-0.5 * ((x - c) / s) ** 2) * y) / np.sum(np.exp(-0.5 * ((x - c) / s) ** 2)) for c in x])
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6))
for ax, key, Pm, yl, letter in [(axs[0], 'cor', C, 'Coronal-plane tilt (°)', 'a'), (axs[1], 'hor', H, 'Horizontal-plane tilt (°)', 'b')]:
    ax.fill_between(pb, sm(pb, np.percentile(Pm, 25, 0)), sm(pb, np.percentile(Pm, 75, 0)), color=COL['pax'], alpha=0.2, lw=0)
    ax.plot(pb, sm(pb, np.median(Pm, 0)), c=COL['pax'], label='Paxinos (sagittal plates)')
    ax.plot(b, V[f'duke_{key}'], c=COL['duke'], lw=1, label='Duke MRI')
    ax.plot(b, V[f'perens_{key}'], c=COL['perens'], lw=1, label='Perens MRI')
    DL = json.load(open('duke_levelled_profile.json')); dk = {'cor': 'cor', 'hor': 'hor'}[key]
    ax.plot(DL['b'], sm(DL['b'], DL[dk]), c=COL['avg'], lw=2, label='Duke shape at mean tilt (atlas)')
    if key == 'cor':
        ax.axhline(V['mean'], c=COL['avg'], lw=0.8, ls='--', label=f"Single tilt, Duke + Perens mean ({V['mean']:.1f}°)")
        ax.errorbar([-2], [5], yerr=[[4], [3]], fmt='D', ms=4, c=COL['ibl'], elinewidth=0.8, capsize=0, label='IBL probe tracks')
    ax.axhline(0, c='0.7', lw=0.5); ax.set_xlim(3.5, -7.5); ax.set_xlabel('AP from bregma (mm)'); ax.set_ylabel(yl); panel(ax, letter)
axs[0].set_ylim(-7, 10); axs[1].set_ylim(-18, 10); axs[0].legend(loc='lower left', ncol=1)
fig.tight_layout(); fig.savefig('figures/tilt_summary.png'); print('ok')
