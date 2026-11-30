"""Target in-skull atlas -> Allen CCF: global affine, then local affines along target AP.
usage: multi_tilt.py <target name> [sigma_mm]   (reads tgt_<name>.npy, allen_cls_sdf50.npy)"""
import numpy as np, json, sys
from scipy import ndimage as ndi
from scipy.optimize import least_squares
name = sys.argv[1]; HW = float(sys.argv[2]) if len(sys.argv) > 2 else 0.6
sdf = np.load('allen_cls_sdf50.npy', mmap_mode='r'); S = [np.asarray(sdf[g], np.float32) for g in range(sdf.shape[0])]
import os
P = np.load(f'tgt_{name}.npy'); EX = [int(v) for v in os.environ.get('EXCL', '').split()]
P = P[~np.isin(P[:, 3].astype(int), EX)]; X = P[:, :3].astype(float); G = P[:, 3].astype(int)
TAG = os.environ.get('TAG', '')
rng = np.random.default_rng(1)
def res(A, t, Xs, Gs):
    q = (Xs @ A.T + t) / 0.05; r = np.empty(len(Xs))
    for g in np.unique(Gs):
        k = Gs == g; r[k] = ndi.map_coordinates(S[g], q[k].T, order=1, mode='nearest')
    return r
up = lambda x: (x[:9].reshape(3, 3), x[9:])
ang = lambda A: float(np.degrees(np.arctan2((A @ [0, 1., 0])[0], (A @ [0, 1., 0])[1])))
k = rng.choice(len(X), min(80000, len(X)), replace=False); Xg, Gg = X[k], G[k]
ac = np.argwhere(np.asarray(sdf[0]) < 0).mean(0) * 0.05; pc = X[G == 0].mean(0)
x0 = np.r_[np.eye(3).ravel(), ac - pc]
fg = lambda x: res(*up(x), Xg, Gg)
xs = np.r_[np.full(9, 0.01), np.full(3, 0.05)]
sg = least_squares(fg, x0, loss='soft_l1', f_scale=0.2, x_scale=xs)           # coarse
sg = least_squares(fg, sg.x, loss='soft_l1', f_scale=0.1, x_scale=xs)         # fine
A0, t0 = up(sg.x); sv = np.linalg.svd(A0, compute_uv=False)
print(f'{name}: global median |r| {np.median(np.abs(fg(sg.x)))*1000:.0f} um, plane angle {ang(A0):+.2f}, scales {np.round(sv,4)}')
lo, hi = np.percentile(X[G == 0, 0], [0.5, 99.5]); out = []
for c in np.arange(lo + 0.6, hi - 0.4, 0.4):
    w = np.exp(-0.5 * ((X[:, 0] - c) / HW) ** 2); sel = np.where(w > 0.05)[0]
    if len(sel) > 40000: sel = rng.choice(sel, 40000, replace=False, p=w[sel] / w[sel].sum())
    Xs, Gs = X[sel], G[sel]; ws = np.sqrt(np.exp(-0.5 * ((Xs[:, 0] - c) / HW) ** 2))
    fl = lambda x: np.r_[ws * res(*up(x), Xs, Gs) / np.sqrt(len(Xs)) * 30, (x[:9] - A0.ravel()) * 0.5]
    sl = least_squares(fl, sg.x, loss='soft_l1', f_scale=0.1, x_scale=xs); A, t = up(sl.x)
    cen = np.array([c, np.median(X[G == 0, 1]), np.median(X[G == 0, 2])])
    aap = float((cen @ A.T + t)[0]); med = float(np.median(np.abs(res(A, t, Xs, Gs))) * 1000)
    out.append(dict(tgt_ap=float(c), allen_ap_mm=aap, angle=ang(A), med_um=med, A=A.tolist(), t=t.tolist()))
    print(f'  {name} AP {c:6.2f} -> Allen AP {aap:5.2f}  angle {ang(A):+6.2f}  med {med:3.0f} um', flush=True)
json.dump(dict(name=name, global_angle=ang(A0), A0=A0.tolist(), t0=t0.tolist(), blocks=out), open(f'tilt_{name}{TAG}_{HW}.json', 'w'))
