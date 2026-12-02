"""Step 7b. Duke-shape stereotaxic -> CCF map (Toronto size, standard bregma), rotated about bregma in the sagittal plane so
that its brain-wide mean coronal tilt equals the in-skull mean (Duke + Perens overall tilts)."""
import json, numpy as np
from scipy.optimize import brentq
from mean_transform import duke
TARGET = json.load(open('avg_profile.json'))['mean']                 # 4.54 deg, CCF units
BS = np.arange(-7.0, 3.01, 0.25)
def rot(X, d):                                                        # rotate stereo (AP ant+, DV ventral+) about bregma
    c, s = np.cos(np.radians(d)), np.sin(np.radians(d)); Y = X.copy()
    Y[:, 1] = c * X[:, 1] - s * X[:, 2]; Y[:, 2] = s * X[:, 1] + c * X[:, 2]; return Y
def angles(f, b, ml=1.0):
    C = f(np.array([[ml, b, 1.], [ml, b, 5.], [ml, b + 0.5, 3.], [ml, b - 0.5, 3.]]))
    return np.degrees(np.arctan2(C[1, 1] - C[0, 1], C[1, 2] - C[0, 2])), np.degrees(np.arctan2(C[3, 2] - C[2, 2], C[3, 1] - C[2, 1]))
def mean_cor(f): return np.mean([angles(f, b)[0] for b in BS])
DELTA = brentq(lambda d: mean_cor(lambda X: duke(rot(X, d))) - TARGET, -10, 10)
levelled = lambda X: duke(rot(X, DELTA))
if __name__ == '__main__':
    print(f'Duke (Toronto size, std bregma) mean coronal {mean_cor(duke):.2f}; rotation applied {DELTA:+.2f} deg -> mean coronal {mean_cor(levelled):.2f} (target {TARGET:.2f})')
    A = np.array([angles(levelled, b) for b in BS])
    print(f'levelled Duke: horizontal mean {A[:,1].mean():.2f}; front (> +1) coronal {A[BS>1,0].mean():.1f} horizontal {A[BS>1,1].mean():.1f}; hindbrain (< -4) coronal {A[BS<-4,0].mean():.1f} horizontal {A[BS<-4,1].mean():.1f}')
    print('bregma ->', np.round(levelled(np.zeros((1, 3)))[0], 3))
    json.dump(dict(delta=DELTA, b=BS.tolist(), cor=A[:, 0].tolist(), hor=A[:, 1].tolist()), open('duke_levelled_profile.json', 'w'))
