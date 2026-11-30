"""Coronal- and horizontal-plane tilt along AP from the Duke (and Perens) 3D block fits, using the blended
forward mapping stereo (atlas frame, bregma origin) -> Allen mm. Angles in the unscaled Allen CCF:
coronal  = angle of the image of the stereotaxic DV axis (+ = ventral end posterior)
horizontal = angle of the image of the stereotaxic AP axis, as Allen-DV change going posterior (- = rises dorsally)."""
import json, numpy as np
BREG = dict(duke=0.0, perens=6.75)            # target AP (posterior +) of bregma
DV0 = dict(duke=0.0, perens=0.4)              # target DV of the skull reference plane
def forward(key):
    B = json.load(open(f'tilt_{key}_0.6.json'))['blocks']
    c = np.array([b['tgt_ap'] for b in B]); As = np.array([b['A'] for b in B]); ts = np.array([b['t'] for b in B])
    def f(X):
        X = np.atleast_2d(X); ap = np.clip(X[:, 0], c[0], c[-1]); i = np.clip(np.searchsorted(c, ap) - 1, 0, len(c) - 2)
        w = ((ap - c[i]) / (c[i + 1] - c[i]))[:, None]
        Y0 = np.einsum('nij,nj->ni', As[i], X) + ts[i]; Y1 = np.einsum('nij,nj->ni', As[i + 1], X) + ts[i + 1]
        return Y0 * (1 - w) + Y1 * w
    return f
def angles(key, b, ml=0.75, d=3.0, h=0.5):
    f = forward(key); ap = BREG[key] - b; mlx = ml if key == 'duke' else 5.675 + ml   # Perens ML: midline 5.675 (227*0.025)
    dv = DV0[key] + d
    P = f(np.array([[ap, dv - 2, mlx], [ap, dv + 2, mlx], [ap - h, dv, mlx], [ap + h, dv, mlx]]))
    cor = np.degrees(np.arctan2(P[1, 0] - P[0, 0], P[1, 1] - P[0, 1]))
    hor = np.degrees(np.arctan2(P[3, 1] - P[2, 1], P[3, 0] - P[2, 0]))
    return cor, hor
if __name__ == '__main__':
    out = {}
    for key in ['duke', 'perens']:
        bs = np.arange(-7.0, 3.51, 0.25); r = np.array([angles(key, b) for b in bs]); out[key] = dict(b=bs.tolist(), cor=r[:, 0].tolist(), hor=r[:, 1].tolist())
        print(key); [print(f'  bregma {b:+5.2f}: coronal {c:+5.1f}  horizontal {h:+6.1f}') for b, (c, h) in zip(bs, r) if abs(b * 2 - round(b * 2)) < 1e-6 and round(b * 2) % 2 == 0]
    json.dump(out, open('shear_profile.json', 'w'))
