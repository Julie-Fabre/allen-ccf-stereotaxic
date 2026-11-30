"""Mean in-skull transform: Duke and Perens maps, each rescaled to Toronto size and aligned to the standard bregma,
then averaged point by point. Stereotaxic X = [ML (+ toward larger CCF ML), AP (+ anterior), DV (+ ventral)] mm -> CCF mm [ML, AP, DV]."""
import json, numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
from shear_profile import forward
T = dict(AP=1.031, DV=0.885, ML=0.952)                                     # Toronto: live / Allen
SZ = {}
for k in ['duke', 'perens']:
    A = np.array(json.load(open(f'tilt_{k}_0.6.json'))['A0']); s = np.linalg.norm(np.linalg.inv(A), axis=0)
    SZ[k] = dict(AP=s[0], DV=s[1], ML=s[2])                                 # atlas size / Allen size
R = {k: np.array([SZ[k]['ML'] / T['ML'], SZ[k]['AP'] / T['AP'], SZ[k]['DV'] / T['DV']]) for k in SZ}   # Toronto-size -> atlas coords
Z = np.load('duke_ants/duke_lookup.npz')
b2c = RGI((Z['breg_ml'], Z['breg_ap'], Z['breg_dv']), Z['breg2ccf'], bounds_error=False, fill_value=np.nan)
fP = forward('perens')
def raw_duke(X):  return b2c(X * R['duke']) / 100                                    # CCF mm [ML, AP, DV]
def raw_per(X):
    Y = X * R['perens']; Q = fP(np.c_[6.75 - Y[:, 1], 0.4 + Y[:, 2], 5.675 + Y[:, 0]]); return np.c_[Q[:, 2], Q[:, 0], Q[:, 1]]
BSTD = np.array([5.705, 5.20, 0.44])                                                # standard bregma, CCF mm [ML, AP, DV]
off = {k: BSTD - f(np.zeros((1, 3)))[0] for k, f in [('duke', raw_duke), ('perens', raw_per)]}
duke = lambda X: raw_duke(X) + off['duke']; per = lambda X: raw_per(X) + off['perens']
mean = lambda X: 0.5 * (duke(X) + per(X))
def single(X, r=5.3):                                                                # Toronto scaling + r deg after scaling (Explorer / pixelmap)
    S = np.diag([0.952, -1.031, 0.885]); c, s = np.cos(np.radians(r)), np.sin(np.radians(r))
    Rm = np.array([[1, 0, 0], [0, c, -s], [0, s, c]]); return (X @ np.linalg.inv(S @ Rm)) + BSTD
if __name__ == '__main__':
    print('rescale factors (atlas coords per Toronto-size mm) ML/AP/DV:', {k: np.round(v, 3).tolist() for k, v in R.items()})
    print('bregma shifts applied (CCF mm ML/AP/DV):', {k: np.round(v, 3).tolist() for k, v in off.items()})
    def ang(f, b, ml=1.0):
        C = f(np.array([[ml, b, 1.], [ml, b, 5.], [ml, b + 0.5, 3.], [ml, b - 0.5, 3.]]))
        return (np.degrees(np.arctan2(C[1, 1] - C[0, 1], C[1, 2] - C[0, 2])), np.degrees(np.arctan2(C[3, 2] - C[2, 2], C[3, 1] - C[2, 1])))
    print('bregma | coronal: Duke Perens MEAN single | horizontal: Duke Perens MEAN single')
    for b in [3, 2, 1, 0, -1, -2, -3, -4, -5, -6, -7]:
        r = [ang(f, b) for f in (duke, per, mean, single)]
        print(f'{b:+3d}    |  ' + ' '.join(f'{x[0]:+5.1f}' for x in r) + '  |  ' + ' '.join(f'{x[1]:+6.1f}' for x in r))
    # position differences: mean transform vs single tilt, over the brain (in stereotaxic mm, approx via Toronto scaling)
    rng = np.random.default_rng(0); X = np.c_[rng.uniform(0.3, 3, 40000), rng.uniform(-7.5, 3.5, 40000), rng.uniform(0.5, 6, 40000)]
    d = (mean(X) - single(X)) * np.array([0.952, 1.031, 0.885]); ok = np.isfinite(d).all(1); d, X = d[ok], X[ok]
    for name, m in [('front (> +1)', X[:, 1] > 1), ('middle', (X[:, 1] <= 1) & (X[:, 1] > -4)), ('hindbrain (< -4)', X[:, 1] <= -4)]:
        print(f'mean vs single 5.3, {name:16s}: |AP| median {np.median(abs(d[m,1])):.2f} / 90% {np.percentile(abs(d[m,1]),90):.2f}   |DV| median {np.median(abs(d[m,2])):.2f} / 90% {np.percentile(abs(d[m,2]),90):.2f}  mm')
