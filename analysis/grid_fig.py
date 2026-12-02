"""Allen in each stereotaxic frame, with a straight 1 mm grid (solid: coronal planes; dashed: horizontal planes).
(a) Allen CCF, bregma-relative; (b) Allen scaled to in-skull size (Toronto); (c-e) Allen warped to fit Franklin & Paxinos,
Duke and Perens, with that atlas's own brain outline; (f) the stereotaxic Allen atlas (Duke shape, 4.5° mean tilt).
Sagittal, about 1 mm lateral. x axis: bregma AP, anterior to the left."""
import os, json, numpy as np
os.environ['FULL'] = '1'
from scipy.interpolate import RegularGridInterpolator as RGI
from plot_style import plt, panel
import atlas_slices as S
import pax_sag_smooth as SS
from shear_profile import forward
from duke_levelled import levelled
LAT = S.LAT
Pp = np.array(json.load(open(f'pax_smooth_{S.PAGE}.json'))['P'])
Z = np.load('duke_ants/duke_lookup.npz')
b2c = RGI((Z['breg_ml'], Z['breg_ap'], Z['breg_dv']), Z['breg2ccf'], bounds_error=False, fill_value=np.nan)
fP = forward('perens')
# stereotaxic (bregma AP anterior+, depth) -> Allen CCF mm (AP, DV)
def g_allen(b, d):  return S.BREGMA[0] - b, S.BREGMA[1] + d
def g_scaled(b, d): Y = S.from_scaled(np.c_[-b, d]); return Y[:, 0], Y[:, 1]
def g_pax(b, d):    Y = SS.mapping(Pp, np.c_[-b, d]); return Y[:, 0], Y[:, 1]
def g_duke(b, d):   C = b2c(np.c_[np.full(len(b), LAT), b, d]) / 100; return C[:, 1], C[:, 2]
def g_per(b, d):    Y = fP(np.c_[6.75 - b, 0.4 + d, np.full(len(b), 5.675 + LAT)]); return Y[:, 0], Y[:, 1]
def g_atlas(b, d):  C = levelled(np.c_[np.full(len(b), LAT), b, d]); return C[:, 1], C[:, 2]
BX = np.arange(5.8, -9.21, -0.025); DY = np.arange(-1.2, 8.21, 0.025); BB, DD = np.meshgrid(BX, DY)
PANELS = [('Allen CCF', g_allen, None, 'w'),
          ('Allen scaled to in-skull size (Toronto MRI)', g_scaled, None, 'w'),
          ('Allen warped to fit Franklin & Paxinos', g_pax, S.paxinos()[1], S.COL['pax']),
          ('Allen warped to fit Duke MRI', g_duke, S.mri('duke')[1], S.COL['duke']),
          ('Allen warped to fit Perens MRI', g_per, S.mri('perens')[1], S.COL['perens']),
          ('Stereotaxic Allen atlas (this repository)', g_atlas, None, S.COL['single'])]
fig, axs = plt.subplots(3, 2, figsize=(7.2, 7.4), sharex=True, sharey=True); axs = axs.ravel()
for n, (ax, (title, g, O, col)) in enumerate(zip(axs, PANELS)):
    ap, dv = g(BB.ravel(), DD.ravel())
    ok = np.isfinite(ap) & np.isfinite(dv); v = np.zeros(ap.size); v[ok] = S.allen_at(ap[ok], dv[ok])
    ax.imshow(v.reshape(BB.shape), cmap='gray', extent=[BX[0], BX[-1], DY[-1], DY[0]], vmin=-0.05, vmax=1.05)
    if O is not None: ax.scatter(-O[:, 0], O[:, 1], s=0.3, c=col, lw=0, rasterized=True)
    for b in np.arange(5, -9, -1.0): ax.plot([b, b], [0, 7], c=col, lw=1.2 if b == 0 else 0.5, alpha=0.8)
    for d in np.arange(0, 7.01, 1.0): ax.plot([5, -8], [d, d], c=col, lw=0.5, ls='--', alpha=0.8)
    ax.set_xlim(BX[0], BX[-1]); ax.set_ylim(DY[-1], DY[0]); ax.set_aspect('equal')
    ax.set_xticks(np.arange(4, -9, -2)); ax.set_yticks(np.arange(0, 8, 2))
    ax.set_xlabel('AP from bregma (mm)'); ax.set_ylabel('depth (mm)')
    ax.set_title(title, loc='left'); panel(ax, 'abcdef'[n]); ax.label_outer()
fig.tight_layout(); fig.savefig('figures/grid_summary.png'); print('ok')
