import json, numpy as np, matplotlib, config; matplotlib.use('Agg'); import matplotlib.pyplot as plt
V = json.load(open('avg_profile.json')); b = np.array(V['b'])
R = [json.load(open(f'pax_smooth_{p}.json')) for p in [132, 134, 136, 138, 140]]
pb = np.array([x[0] for x in R[0]['prof']]); C = np.array([[x[1] for x in r['prof']] for r in R]); H = np.array([[x[2] for x in r['prof']] for r in R])
def sm(x, y, s=0.75):
    x, y = np.array(x), np.array(y); return np.array([np.sum(np.exp(-0.5 * ((x - c) / s) ** 2) * y) / np.sum(np.exp(-0.5 * ((x - c) / s) ** 2)) for c in x])
PAX, DUKE, PER, AVG = '#9a5b34', '#d19a1a', '#2a7fb8', '#111111'
fig, axs = plt.subplots(1, 2, figsize=(13, 4.9), sharex=True)
for ax, key, Pm, title in [(axs[0], 'cor', C, 'Coronal planes: sets where a probe drifts in AP with depth'),
                           (axs[1], 'hor', H, 'Horizontal planes: sets depth errors far from bregma')]:
    q1, q3 = sm(pb, np.percentile(Pm, 25, 0)), sm(pb, np.percentile(Pm, 75, 0))
    ax.fill_between(pb, q1, q3, color=PAX, alpha=0.18, lw=0)
    ax.plot(pb, sm(pb, np.median(Pm, 0)), c=PAX, lw=2.2, label='Franklin & Paxinos sagittal plates (median of 5; band = middle 3)')
    ax.plot(b, V[f'duke_{key}'], c=DUKE, lw=1.3, label='Duke in-skull MRI')
    ax.plot(b, V[f'perens_{key}'], c=PER, lw=1.3, label='Perens in-skull MRI')
    ax.plot(b, V[f'avg_{key}'], c=AVG, lw=3, label='In-skull average (Duke + Perens)')
    if key == 'cor':
        ax.axhline(V['mean'], c=AVG, lw=1.2, ls='--'); ax.text(-6.9, V['mean'] + 0.35, f"recommended single value: {V['mean']:.1f}°", fontsize=8.5, ha='right')
        ax.plot([-2, -2], [1, 8], c='#c0392b', lw=1.2, alpha=0.6); ax.plot([-2], [5], 'D', ms=8, mfc='#c0392b', mec='white', mew=1.4, label='IBL probe tracks (mean of 99; bar = range of lab means)')
        ax.set_ylim(-7, 10)
    else:
        ax.set_ylim(-18, 10)
    ax.axhline(0, c='#ccc', lw=0.8); ax.set_xlim(3.5, -7.5); ax.set_title(title, loc='left', fontsize=10.5)
    ax.set_xlabel('Bregma AP (mm)'); ax.grid(axis='y', c='#eee')
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
axs[0].set_ylabel('Tilt relative to the Allen CCF (°)')
axs[0].legend(fontsize=7.8, frameon=False, loc='lower left')
fig.text(0.01, 0.01, 'Angles measured in the Allen CCF as published (before any rescaling).\nCoronal +: the bottom of a stereotaxic coronal plane sits further back in Allen. '
         'Horizontal −: a stereotaxic horizontal plane rises going back in Allen. Curves smoothed over 0.75 mm.', fontsize=7.5, color='#555')
fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig('figures/tilt_summary.png', dpi=140); print('ok')
