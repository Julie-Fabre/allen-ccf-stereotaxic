"""Evaluate the ANTs Allen<->Duke mapping and export lookup grids.
Physical frames (mm): Allen [AP, DV, ML] = CCF index*0.01 (10 um) ; Duke [AP_post, DV_vent, ML] (bregma origin, skull plane DV 0).
Explorer convention for export: bregma [ML (+ = towards larger CCF ML), AP (+ anterior), DV (+ ventral)] mm."""
import os, json, numpy as np, pandas as pd, ants, scipy.io as sio
from scipy import ndimage as ndi
OUT = os.environ.get('OUTDIR', 'duke_ants'); R = json.load(open(f'{OUT}/reg.json'))
def pts_apply(P, tl, inv=None):
    df = pd.DataFrame(P, columns=['x', 'y', 'z'])
    o = ants.apply_transforms_to_points(3, df, tl, whichtoinvert=inv)
    return o[['x', 'y', 'z']].to_numpy()
# --- direction check with region centroids (thalamus 16, CP 6, CBX 28) ---
A = np.load('cls_allen.npy'); D = np.load('cls_duke.npy')
def cen_allen(c): return np.argwhere(A == c).mean(0) * 0.025
def cen_duke(c):
    kji = np.argwhere(D == c).mean(0); return np.array([11.9575 - 0.03 * kji[1], 8.0385 - 0.03 * kji[0], 5.6175 - 0.03 * kji[2]])
F = R['fwd']
d2a = lambda P: pts_apply(P, F, None)
err = np.mean([np.linalg.norm(d2a(cen_duke(c)[None])[0] - cen_allen(c)) for c in [16, 6, 28, 15, 1]])
print(f'Duke->Allen (fwd list): mean centroid error {err:.3f} mm')
js = json.load(open('tilt_duke_0.6.json')); A0i = np.linalg.inv(np.array(js['A0'])); t0 = np.array(js['t0'])
def a2d(Y, it=25):
    X = (Y - t0) @ A0i.T
    for _ in range(it):
        X = X - (d2a(X) - Y) @ A0i.T
    return X
err = np.mean([np.linalg.norm(a2d(cen_allen(c)[None])[0] - cen_duke(c)) for c in [16, 6, 28, 15, 1]])
print(f'Allen->Duke (numeric inverse): mean centroid error {err:.3f} mm')
# round trip
P = np.c_[np.random.default_rng(0).uniform(-3, 7, 2000), np.random.default_rng(1).uniform(0.5, 6, 2000), np.random.default_rng(2).uniform(-3, 3, 2000)]
rt = np.linalg.norm(a2d(d2a(P)) - P, axis=1); print(f'round trip Duke->Allen->Duke (numeric inverse): median {np.median(rt)*1000:.1f} um, 99% {np.percentile(rt, 99)*1000:.1f} um')
# --- coronal / horizontal angles along AP (in Allen, ML 0.75) ---
prof = []
for b in np.arange(-7.0, 3.01, 0.5):
    ap = -b
    Q = d2a(np.array([[ap, 1.0, 0.75], [ap, 5.0, 0.75], [ap - 0.5, 3.0, 0.75], [ap + 0.5, 3.0, 0.75]]))
    cor = np.degrees(np.arctan2(Q[1, 0] - Q[0, 0], Q[1, 1] - Q[0, 1])); hor = np.degrees(np.arctan2(Q[3, 1] - Q[2, 1], Q[3, 0] - Q[2, 0]))
    prof.append((float(b), float(cor), float(hor))); print(f'  bregma {b:+5.1f}: coronal {cor:+5.1f}  horizontal {hor:+6.1f}')
json.dump(prof, open(f'{OUT}/profile.json', 'w'))
bA = d2a(np.array([[0.0, 0.0, 0.0]]))[0]; print('Duke bregma (skull) in Allen mm [AP,DV,ML]:', np.round(bA, 3))
# --- export grids ---
step = 0.1
ml = np.arange(-5.0, 5.0001, step); apb = np.arange(-8.5, 5.0001, step); dv = np.arange(-1.0, 8.0001, step)
G = np.stack(np.meshgrid(ml, apb, dv, indexing='ij'), -1).reshape(-1, 3)            # [ML, AP ant, DV]
Y = d2a(np.c_[-G[:, 1], G[:, 2], G[:, 0]])                                           # Allen [AP, DV, ML] mm
breg2ccf = np.c_[Y[:, 2], Y[:, 0], Y[:, 1]].reshape(len(ml), len(apb), len(dv), 3) * 100   # CCF 10um voxels [ML, AP, DV]
cml = np.arange(0, 11.4001, step); cap = np.arange(0, 13.2001, step); cdv = np.arange(0, 8.0001, step)
C = np.stack(np.meshgrid(cml, cap, cdv, indexing='ij'), -1).reshape(-1, 3)          # CCF mm [ML, AP, DV]
X = a2d(np.c_[C[:, 1], C[:, 2], C[:, 0]])                                           # Duke [AP_post, DV, ML]
ccf2breg = np.c_[X[:, 2], -X[:, 0], X[:, 1]].reshape(len(cml), len(cap), len(cdv), 3)      # bregma mm [ML, AP ant, DV]
np.savez_compressed(f'{OUT}/duke_lookup.npz', breg_ml=ml, breg_ap=apb, breg_dv=dv, breg2ccf=breg2ccf.astype(np.float32),
                    ccf_ml=cml * 100, ccf_ap=cap * 100, ccf_dv=cdv * 100, ccf2breg=ccf2breg.astype(np.float32))
sio.savemat(f'{OUT}/duke_lookup.mat', dict(breg_ml=ml, breg_ap=apb, breg_dv=dv, breg2ccf=breg2ccf.astype(np.float32),
                                          ccf_ml=cml * 100, ccf_ap=cap * 100, ccf_dv=cdv * 100, ccf2breg=ccf2breg.astype(np.float32)), do_compression=True)
print('saved lookup grids', breg2ccf.shape, ccf2breg.shape)
