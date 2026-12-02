"""How far stereotaxic atlases are from Allen. (a) Allen CCF slice, (b) the same slice scaled to in-skull size (Toronto)
with the standard bregma at 0, (c-e) each stereotaxic atlas rotated and scaled onto the scaled Allen slice (fitted on
bregma +3.5 to -4 mm) with its own 1 mm stereotaxic frame, (f) the recommended single tilt. Sagittal, ~1 mm lateral.
x axis: bregma AP, anterior positive, anterior to the left."""
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from plot_style import plt, panel
import atlas_slices as S
from mean_transform import single
A = np.load('cls_allen.npy'); asl = A[:, :, int(round((5.7 + S.LAT) / 0.025))].astype(int)          # [AP, DV]
def sdf(m): return (ndi.distance_transform_edt(~m) - ndi.distance_transform_edt(m)) * 0.025
So = sdf(ndi.binary_fill_holes(asl > 0)); Sv = sdf(np.isin(asl, [41, 42, 43]))
def fit(O, V, win=(-3.5, 4.0)):
    """rotation + AP/DV scale + shift, atlas [AP post, DV] -> scaled Allen frame, fitted on outline + ventricles"""
    o = O[(O[:, 0] >= win[0]) & (O[:, 0] <= win[1])][::2]; v = V[(V[:, 0] >= win[0]) & (V[:, 0] <= win[1])]
    def model(p):
        th, sa, sd, ta, td = p; c, s = np.cos(th), np.sin(th); return np.array([[c, -s], [s, c]]) @ np.diag([sa, sd]), np.array([ta, td])
    look = lambda F, X: ndi.map_coordinates(F, (S.from_scaled(X) / 0.025).T, order=1, mode='nearest')
    def res(p):
        M, t = model(p)
        r2 = look(Sv, v @ M.T + t) if len(v) else np.zeros(0)
        return np.r_[look(So, o @ M.T + t), r2 * np.sqrt(max(1, len(o) / max(1, len(v))) * 0.5)]
    best = None
    for th0 in np.radians([-15, -5, 5, 15]):
        s1 = least_squares(res, [th0, 1.0, 1.0, 0.0, 0.0], loss='soft_l1', f_scale=0.2, x_scale=[.01, .01, .01, .05, .05])
        s2 = least_squares(res, s1.x, loss='soft_l1', f_scale=0.05, x_scale=[.01, .01, .01, .05, .05])
        if best is None or s2.cost < best.cost: best = s2
    return model(best.x), np.degrees(best.x[0])
def show(ax, scaled):
    if scaled:
        x0, x1 = -(0 - S.BREGMA[0]) * S.SCALE[0], -(13.2 - S.BREGMA[0]) * S.SCALE[0]
        y0, y1 = (0 - S.BREGMA[1]) * S.SCALE[1], (8.0 - S.BREGMA[1]) * S.SCALE[1]
    else:
        x0, x1, y0, y1 = S.BREGMA[0], S.BREGMA[0] - 13.2, -S.BREGMA[1], 8.0 - S.BREGMA[1]
    ax.imshow(S.IMG, cmap='gray', extent=[x0, x1, y1, y0], vmin=-0.05, vmax=1.05)
    ax.set_xlim(5.8, -9.2); ax.set_ylim(8.2, -1.2); ax.set_aspect('equal')
    ax.set_xticks(np.arange(4, -9, -2)); ax.set_yticks(np.arange(0, 8, 2))
    ax.set_xlabel('AP from bregma (mm)'); ax.set_ylabel('depth (mm)')
def frame(ax, tf, col):
    for a in np.arange(-5, 9.01, 1.0):
        L = tf(np.c_[[a, a], [0, 7]]); ax.plot(-L[:, 0], L[:, 1], c=col, lw=0.4, alpha=0.7)
    for d in np.arange(0, 7.01, 1.0):
        L = tf(np.c_[[-5, 9], [d, d]]); ax.plot(-L[:, 0], L[:, 1], c=col, lw=0.4, alpha=0.7)
    Fr = tf(np.array([[-5, 0], [9, 0], [9, 7], [-5, 7], [-5, 0]])); ax.plot(-Fr[:, 0], Fr[:, 1], c=col, lw=1.2)
    B = tf(np.array([[0, 0], [0, 7]])); ax.plot(-B[:, 0], B[:, 1], c=col, lw=1.4)
fig, axs = plt.subplots(3, 2, figsize=(7.2, 7.4), sharex=True, sharey=True); axs = axs.ravel()
show(axs[0], False); axs[0].set_title('Allen CCF', loc='left')
show(axs[1], True); axs[1].set_title('Allen scaled to in-skull size (Toronto MRI)', loc='left')
for ax in axs[:2]:
    ax.axvline(0, c='w', lw=0.6, ls=':'); ax.axhline(0, c='w', lw=0.6, ls=':')
src = [('Franklin & Paxinos (sagittal plate)', S.paxinos(), S.COL['pax'], 0.15),
       ('Duke MRI', S.mri('duke'), S.COL['duke'], 0.7), ('Perens MRI', S.mri('perens'), S.COL['perens'], 0.7)]
for ax, (title, (P, O, V), col, ms) in zip(axs[2:5], src):
    (M, t), ang = fit(O, V)
    tf = lambda X, M=M, t=t: X @ M.T + t
    show(ax, True); Q = tf(P); ax.scatter(-Q[:, 0], Q[:, 1], s=ms, c=col, lw=0, rasterized=True)
    frame(ax, tf, col); ax.set_title(f'{title}: rotated {abs(ang):.0f}°', loc='left')
    print(f'{title}: rotation {ang:+.1f} deg (scaled frame)')
def tf_single(X):
    C = single(np.c_[np.full(len(X), S.LAT), -X[:, 0], X[:, 1]]); return S.to_scaled(C[:, 1:])
show(axs[5], True); frame(axs[5], tf_single, S.COL['single'])
axs[5].set_title('Recommended single tilt: 5.3° (4.5° in Allen units)', loc='left')
for n, ax in enumerate(axs):
    panel(ax, 'abcdef'[n]); ax.label_outer()
    for ln in ax.lines: ln.set_clip_on(True)
    for c in ax.collections: c.set_clip_on(True)
fig.tight_layout(); fig.savefig('figures/overlay_allen.png'); print('ok')
