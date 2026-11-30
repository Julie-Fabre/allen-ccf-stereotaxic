"""2x2: Paxinos sagittal plate, Duke, Perens, and the recommended transform, each with its 1 mm stereotaxic grid
(solid coronal, dashed horizontal) and brain outline, warped onto the same Allen sagittal slice."""
import os, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import ndimage as ndi
from scipy.interpolate import RegularGridInterpolator as RGI
os.environ['FULL'] = '1'
import pax_sag as PS, pax_sag_smooth as SS
from shear_profile import forward
import config
tv = config.allen_template_25um()
J = json.load(open('pax_smooth_136.json')); Pp = np.array(J['P']); LAT = J['lat']            # 0.96 mm
img = tv[:, :, int(round((5.7 + LAT) / 0.025))].T
m = json.load(open('avg_profile.json'))['mean']
Z = np.load('duke_ants/duke_lookup.npz')
b2c = RGI((Z['breg_ml'], Z['breg_ap'], Z['breg_dv']), Z['breg2ccf'], bounds_error=False, fill_value=np.nan)
c2b = RGI((Z['ccf_ml'], Z['ccf_ap'], Z['ccf_dv']), Z['ccf2breg'], bounds_error=False, fill_value=np.nan)
fP = forward('perens')
# --- grid mappers: (bregma AP anterior+, DV below skull) -> Allen mm (AP, DV) on this slice ---
def g_pax(b, d): Y = SS.mapping(Pp, np.c_[-b, d]); return Y[:, 0], Y[:, 1]
def g_duke(b, d): C = b2c(np.c_[np.full(len(b), LAT), b, d]) / 100; return C[:, 1], C[:, 2]
def g_per(b, d): Y = fP(np.c_[6.75 - b, 0.4 + d, np.full(len(b), 5.675 + LAT)]); return Y[:, 0], Y[:, 1]
def g_rec(b, d):
    S = np.array([1.031, 0.885]); r = np.radians(m); R = np.array([[np.cos(r), -np.sin(r)], [np.sin(r), np.cos(r)]])
    Y = (np.c_[-b, d] / S) @ R + np.array([5.20, 0.44]); return Y[:, 0], Y[:, 1]
# --- outlines in Allen coordinates ---
_, Opax, _ = PS.plate(136); Opax = Opax[(Opax[:, 0] > SS.NODES[0]) & (Opax[:, 0] < SS.NODES[-1])]
Ypax = SS.mapping(Pp, Opax)
ap = np.arange(0, 13.2, 0.025); dv = np.arange(0, 8.0, 0.025); AP, DV = np.meshgrid(ap, dv)
Dl = np.load('cls_duke.npy') > 0
Q = c2b(np.c_[np.full(AP.size, 570 + LAT * 100), AP.ravel() * 100, DV.ravel() * 100])
k = np.rint((8.0385 - Q[:, 2]) / 0.03); j = np.rint((11.9575 + Q[:, 1]) / 0.03); i = np.rint((5.6175 - Q[:, 0]) / 0.03)
ok = np.isfinite(k) & (k >= 0) & (k < Dl.shape[0]) & (j >= 0) & (j < Dl.shape[1]) & (i >= 0) & (i < Dl.shape[2])
md = np.zeros(AP.size, bool); md[ok] = Dl[k[ok].astype(int), j[ok].astype(int), i[ok].astype(int)]; md = md.reshape(AP.shape)
def perens_inverse(Y):                    # Allen mm [AP,DV,ML] -> Perens mm, inverting the blended block affines
    B = json.load(open('tilt_perens_0.6.json')); Bk = B['blocks']
    c = np.array([x['tgt_ap'] for x in Bk]); As = np.array([x['A'] for x in Bk]); ts = np.array([x['t'] for x in Bk])
    X = (Y - np.array(B['t0'])) @ np.linalg.inv(np.array(B['A0'])).T
    for _ in range(6):
        a_ = np.clip(X[:, 0], c[0], c[-1]); i_ = np.clip(np.searchsorted(c, a_) - 1, 0, len(c) - 2)
        w = ((a_ - c[i_]) / (c[i_ + 1] - c[i_]))[:, None, None]
        A_ = As[i_] * (1 - w) + As[i_ + 1] * w; t_ = ts[i_] * (1 - w[:, :, 0]) + ts[i_ + 1] * w[:, :, 0]
        X = np.einsum('nij,nj->ni', np.linalg.inv(A_), Y - t_)
    return X
Pl = np.load('cls_perens.npy') > 0
Xp = perens_inverse(np.c_[AP.ravel(), DV.ravel(), np.full(AP.size, 5.7 + LAT)]) / 0.025
mp = ndi.map_coordinates(Pl.astype(np.uint8), Xp.T, order=0, mode='constant', cval=0).reshape(AP.shape) > 0
def outline_pts(mask):
    e = mask & ~ndi.binary_erosion(mask); r, c = np.nonzero(e); return c * 0.025, r * 0.025
PANELS = [('Franklin & Paxinos sagittal plate (one fixed brain)', g_pax, (Ypax[:, 0], Ypax[:, 1]), '#e08a3a', (-8.0, 4.0)),
          ('Duke in-skull MRI', g_duke, md, '#ffc21a', (-7.5, 4.0)),
          ('Perens in-skull MRI', g_per, mp, '#5ab4ff', (-7.5, 4.0)),
          (f'Recommended: MRI scaling + {m:.1f}° tilt (in-skull average), standard bregma', g_rec, None, '#ffffff', (-8.0, 4.0))]
fig, axs = plt.subplots(2, 2, figsize=(14, 9.2))
for ax, (title, g, out, col, (blo, bhi)) in zip(axs.ravel(), PANELS):
    ax.imshow(np.clip(img / 450, 0, 1), cmap='gray', extent=[0, 13.2, 8, 0], vmin=-0.1, vmax=1.05)
    if isinstance(out, np.ndarray): ax.contour(AP, DV, ndi.binary_opening(out, iterations=2).astype(float), [0.5], colors=[col], linewidths=1.3)
    elif out is not None: ax.scatter(out[0], out[1], s=1.2, c=col, lw=0)
    for b in np.arange(np.ceil(blo), bhi + 0.01, 1.0):
        x, y = g(np.full(60, b), np.linspace(0, 6.5, 60)); ax.plot(x, y, c=col, lw=1.1)
        if b in (0.0,): ax.text(x[0], y[0] - 0.15, 'bregma', color=col, fontsize=8, ha='center')
    for d in np.arange(0, 7.01, 1.0):
        x, y = g(np.linspace(blo - 0.5, bhi + 0.5, 90), np.full(90, d)); ax.plot(x, y, c=col, lw=0.7, ls='--')
    ax.set_xlim(0, 13.2); ax.set_ylim(8, -0.3); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, loc='left', fontsize=10)
fig.text(0.01, 0.008, f'Allen template, sagittal slice {LAT:.2f} mm from the midline. Each atlas\'s 1 mm stereotaxic grid (solid: coronal lines; dashed: horizontal lines) and its brain outline (dots / line), mapped onto Allen.\n'
         'Paxinos: smooth 2D fit of the plate. Duke: 3D non-rigid map. Perens: 3D piecewise-affine map.', fontsize=7.8, color='#444')
fig.tight_layout(rect=(0, 0.045, 1, 1)); fig.savefig('figures/grid_summary.png', dpi=115); print('ok')
