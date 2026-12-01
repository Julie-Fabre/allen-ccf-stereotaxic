"""Checks the stereotaxic atlas: region centroids per hemisphere map back to the Allen centroids."""
import config, numpy as np, nibabel as nib, tifffile, os
from mean_transform import mean
A = nib.load('../atlas/ccfv3_stereotaxic_inskull_mean_25um_annotation.nii.gz'); ann = np.asarray(A.dataobj); aff = A.affine
w = lambda ijk: ijk @ aff[:3, :3].T + aff[:3, 3]
allen = tifffile.imread(config.BG + 'allen_mouse_25um_v1.2/annotation.tiff')
for side, xsel, mlsel in [('right (x > 0)', lambda W: W[:, 0] > 0, lambda c: c[:, 2] * 0.025 < 5.7), ('left (x < 0)', lambda W: W[:, 0] < 0, lambda c: c[:, 2] * 0.025 > 5.7)]:
    print(side)
    for rid, nm in [(672, 'CP'), (382, 'CA1'), (733, 'VPM'), (1041, 'paraflocculus'), (6, 'internal capsule')]:
        W = w(np.argwhere(ann == rid)); W = W[xsel(W)]; cs = W.mean(0)
        cc = mean(np.array([[-cs[0], cs[1], -cs[2]]]))[0]
        ca = np.argwhere(allen == rid); ca = ca[mlsel(ca)].mean(0) * 0.025
        print(f'   {nm:16s} stereo centroid ML {cs[0]:+.2f} AP {cs[1]:+.2f} DV {-cs[2]:.2f}  -> CCF vs Allen centroid: {np.linalg.norm(cc - np.array([ca[2], ca[0], ca[1]]))*1000:.0f} um')
