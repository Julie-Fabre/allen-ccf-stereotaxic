"""Step 8. Allen CCFv3 template + annotation resampled into stereotaxic space with the Duke-shape map
(Toronto size, standard bregma, rotated to the mean in-skull tilt of Duke and Perens). Output NIfTI, 25 um, RAS mm, origin = bregma (skull).
World axes: x = right, y = anterior, z = superior (so depth below bregma skull = -z)."""
import numpy as np, tifffile, nibabel as nib, os, time
from scipy import ndimage as ndi
from duke_levelled import levelled as mean
from config import BG
BG = BG + 'allen_mouse_25um_v1.2/'
ann = tifffile.imread(BG + 'annotation.tiff'); ref = tifffile.imread(BG + 'reference.tiff').astype(np.float32)   # [AP, DV, ML] asr, 25 um
RES = 0.025
xs = np.arange(-5.6, 5.6 + 1e-6, RES); ys = np.arange(-8.8, 6.0 + 1e-6, RES); zs = np.arange(-8.0, 0.8 + 1e-6, RES)
A = np.zeros((len(xs), len(ys), len(zs)), np.uint32); T = np.zeros(A.shape, np.float32)
X, Z = np.meshgrid(xs, zs, indexing='ij')
t0 = time.time()
for j, y in enumerate(ys):
    P = np.c_[-X.ravel(), np.full(X.size, y), -Z.ravel()]           # stereo [ML (+ = left, larger CCF ML), AP ant+, DV ventral+]
    C = mean(P)                                                         # CCF mm [ML, AP, DV]
    q = np.c_[C[:, 1], C[:, 2], C[:, 0]].T / RES                        # -> [AP, DV, ML] voxel indices
    ok = np.isfinite(q).all(0); q[:, ~ok] = -1
    A[:, j, :] = ndi.map_coordinates(ann, q, order=0, mode='constant', cval=0).reshape(X.shape)
    T[:, j, :] = ndi.map_coordinates(ref, q, order=1, mode='constant', cval=0).reshape(X.shape)
    if j % 100 == 0: print(f'slab {j}/{len(ys)}  {time.time()-t0:.0f}s', flush=True)
aff = np.diag([RES, RES, RES, 1.0]); aff[:3, 3] = [xs[0], ys[0], zs[0]]
os.makedirs('../atlas', exist_ok=True)
T = np.clip(np.rint(T), 0, 65535).astype(np.uint16)
for arr, name in [(A, 'annotation'), (T, 'template')]:
    img = nib.Nifti1Image(arr, aff); img.header.set_xyzt_units('mm'); img.set_qform(aff, 1); img.set_sform(aff, 1)
    nib.save(img, f'../atlas/ccfv3_stereotaxic_25um_{name}.nii.gz')
print('done', A.shape, f'{time.time()-t0:.0f}s')
