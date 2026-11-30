"""Smooth sagittal fit: Paxinos sagittal plate -> Allen with a 2D affine whose parameters vary smoothly along AP
(nodes every 1 mm, linear interpolation, second-difference penalty). Outputs coronal and horizontal angles along AP.
usage: pax_sag_smooth.py page [page ...]   (writes pax_smooth_<page>.json)"""
import sys, json, numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
import pax_sag as PS
A = np.load('cls_allen.npy')
def sdf(m): return (ndi.distance_transform_edt(~m) - ndi.distance_transform_edt(m)) * 0.025
NODES = np.arange(-4.5, 8.51, 1.0)                      # plate AP, posterior + (bregma +4.5 .. -8.5)
LAM = float(__import__('os').environ.get('LAM', 0.3))
def mats(P):
    th, sa, sd, sh, ta, td = P.T
    c, s = np.cos(th), np.sin(th)
    M = np.stack([np.stack([c * sa, c * sh - s * sd], -1), np.stack([s * sa, s * sh + c * sd], -1)], -2)
    return M, np.stack([ta, td], -1)
def interp(P, ap):
    i = np.clip(np.searchsorted(NODES, ap) - 1, 0, len(NODES) - 2); w = np.clip((ap - NODES[i]) / (NODES[i + 1] - NODES[i]), 0, 1)
    return P[i] * (1 - w)[:, None] + P[i + 1] * w[:, None]
def mapping(P, X):
    Q = interp(P, X[:, 0]); M, t = mats(Q); return np.einsum('nij,nj->ni', M, X) + t
def fit_plate(page):
    lat, O, V = PS.plate(page)
    asl = A[:, :, int(round((5.7 + lat) / 0.025))].astype(int)
    So = sdf(ndi.binary_fill_holes(asl > 0)); Sv = sdf(np.isin(asl, [41, 42, 43]))
    O = O[(O[:, 0] > NODES[0]) & (O[:, 0] < NODES[-1])][::2]; V = V[(V[:, 0] > NODES[0]) & (V[:, 0] < NODES[-1])]
    # global start (rotation+scale+shear), from the existing whole-plate fit
    a, med, x, no, nv, hang = PS.fit(lat, O, V, None)
    P0 = np.tile([x[0], x[1], x[2], x[5], x[3], x[4]], (len(NODES), 1)).astype(float)
    wv = np.sqrt(max(1, len(O) / max(1, len(V))) * 0.5)
    def res(p):
        P = p.reshape(P0.shape)
        r1 = ndi.map_coordinates(So, (mapping(P, O) / 0.025).T, order=1, mode='nearest')
        r2 = ndi.map_coordinates(Sv, (mapping(P, V) / 0.025).T, order=1, mode='nearest') * wv
        d2 = (P[2:] - 2 * P[1:-1] + P[:-2]) * np.array([1.0, 0.5, 0.5, 1.0, 0.5, 0.5]) * LAM * np.sqrt(len(O)) / 10
        return np.r_[r1, r2, d2.ravel()]
    s = least_squares(res, P0.ravel(), loss='soft_l1', f_scale=0.05, x_scale=np.tile([0.01, 0.01, 0.01, 0.01, 0.05, 0.05], len(NODES)), max_nfev=400)
    P = s.x.reshape(P0.shape)
    med = np.median(np.abs(ndi.map_coordinates(So, (mapping(P, O) / 0.025).T, order=1, mode='nearest'))) * 1000
    out = []
    for b in np.arange(3.5, -7.51, -0.25):
        ap = -b; X = np.array([[ap, 1.0], [ap, 5.0], [ap - 0.5, 3.0], [ap + 0.5, 3.0]])
        Y = mapping(P, X)
        cor = np.degrees(np.arctan2(Y[1, 0] - Y[0, 0], Y[1, 1] - Y[0, 1])); hor = np.degrees(np.arctan2(Y[3, 1] - Y[2, 1], Y[3, 0] - Y[2, 0]))
        out.append((float(b), float(cor), float(hor)))
    json.dump(dict(lat=lat, med_um=float(med), nodes=NODES.tolist(), P=P.tolist(), prof=out), open(f'pax_smooth_{page}.json', 'w'))
    print(f'plate p{page} L{lat:.2f}: outline |r| {med:.0f} um', flush=True)
    for b, c, h in out[::4]: print(f'   bregma {b:+5.2f}: coronal {c:+5.1f}  horizontal {h:+6.1f}', flush=True)
if __name__ == '__main__':
    for p in sys.argv[1:]: fit_plate(int(p))
