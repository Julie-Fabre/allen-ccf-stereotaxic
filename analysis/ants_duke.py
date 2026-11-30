"""Dense Allen CCF <-> Duke DMBA (stereotaxic) mapping with ANTs, driven by shared region labels.
Both volumes are put in a physical frame in mm with axes [AP posterior+, DV ventral+, ML]:
  Allen: AP = i*0.025, DV = j*0.025, ML = k*0.025 (CCF mm)
  Duke : AP = posterior distance from bregma, DV = depth below the bregma skull plane, ML = Duke ML (left/right as in file)
Fixed = Duke (stereotaxic), moving = Allen. Several label groups -> clipped signed-distance channels, MeanSquares.
Outputs: duke_ants/ (transforms), and Dice checks. Defaults are the final settings: SyN only, started from the block fit."""
import os, sys, numpy as np, ants
from scipy import ndimage as ndi
OUT = os.environ.get('OUTDIR', 'duke_ants'); os.makedirs(OUT, exist_ok=True)
RES = float(os.environ.get('RES', 0.05))
A = np.load('cls_allen.npy')                                   # 25 um [AP, DV, ML]
D = np.load('cls_duke.npy')                                    # 30 um [k(DV up), j(AP ant), i(ML)]
# Duke -> [AP_post increasing, DV increasing, ML increasing]: AP_post = 11.9575-0.03j, DV = 8.0385-0.03k, ML = 5.6175-0.03i
Dn = np.transpose(D, (1, 0, 2))[::-1, ::-1, ::-1]              # [j, k, i] flipped -> AP_post, DV, ML increasing
d_origin = (11.9575 - 0.03 * (D.shape[1] - 1), 8.0385 - 0.03 * (D.shape[0] - 1), 5.6175 - 0.03 * (D.shape[2] - 1))
GROUPS = {'outline': None, 'vent': [41, 42, 43, 44], 'hipp': [1, 2], 'str': [6, 7, 11], 'th': [16], 'hy': [15, 14],
          'cbx': [28], 'ctx': [13, 3], 'mb': [17, 18, 19, 20, 21], 'hind': [22, 23, 24, 25, 26, 27], 'wm': [29, 33, 35, 38, 39, 40]}
def sdf(m, sp):
    if not m.any(): return None
    d = (ndi.distance_transform_edt(~m, sampling=sp) - ndi.distance_transform_edt(m, sampling=sp))
    return np.clip(d, -1.0, 1.0).astype(np.float32)
def channels(L, sp):
    out = {}
    for g, ids in GROUPS.items():
        m = ndi.binary_fill_holes(L > 0) if ids is None else np.isin(L, ids)
        out[g] = sdf(m, sp)
    return out
def to_img(arr, sp, origin):
    return ants.from_numpy(arr, origin=tuple(float(o) for o in origin), spacing=tuple(float(s) for s in sp))
def resample(img):
    return ants.resample_image(img, (RES, RES, RES), use_voxels=False, interp_type=0)
# downsample labels first (nearest) for speed
Ai = to_img(A.astype(np.float32), (0.025,) * 3, (0, 0, 0)); Di = to_img(Dn.astype(np.float32), (0.03,) * 3, d_origin)
Ar = ants.resample_image(Ai, (RES,) * 3, use_voxels=False, interp_type=1).numpy().astype(int)
Dr = ants.resample_image(Di, (RES,) * 3, use_voxels=False, interp_type=1).numpy().astype(int)
a_or, d_or = Ai.origin, Di.origin
CA = channels(Ar, (RES,) * 3); CD = channels(Dr, (RES,) * 3)
keys = [g for g in GROUPS if CA[g] is not None and CD[g] is not None]
print('channels:', keys, flush=True)
fixed = {g: to_img(CD[g], (RES,) * 3, d_or) for g in keys}; moving = {g: to_img(CA[g], (RES,) * 3, a_or) for g in keys}
# initial: our global block-fit affine (Duke -> Allen, [AP,DV,ML]) as the ANTs initial moving transform
import json
js = json.load(open('tilt_duke_0.6.json')); A0, t0 = np.array(js['A0']), np.array(js['t0'])
# Duke frame here uses ML = Duke ML exactly as the block fit (same convention), so A0 applies directly.
init = ants.create_ants_transform(transform_type='AffineTransform', dimension=3,
                                  matrix=A0, translation=t0, center=(0.0, 0.0, 0.0))
ants.write_transform(init, f'{OUT}/init.mat')
INIT = f'{OUT}/init.mat'
if os.environ.get('INIT', 'block') == 'block':
    # displacement field from the block fit: Duke point x -> Allen point f(x); ANTs warp: moving point = x + u(x)
    from shear_profile import forward
    fb = forward('duke'); ref = fixed['outline']; sh = ref.shape
    ii = np.stack(np.meshgrid(*[np.arange(n) for n in sh], indexing='ij'), -1).reshape(-1, 3)
    X = np.array(ref.origin) + ii * RES
    U = (fb(X) - X).reshape(*sh, 3).astype(np.float32)
    field = ants.from_numpy(U, origin=ref.origin, spacing=ref.spacing, has_components=True)
    ants.image_write(field, f'{OUT}/init_block_warp.nii.gz'); INIT = [f'{OUT}/init_block_warp.nii.gz']
extras = [('meansquares', fixed[g], moving[g], 1.0, 0) for g in keys if g != 'outline']
reg = ants.registration(fixed=fixed['outline'], moving=moving['outline'], type_of_transform=os.environ.get('TT', 'SyNOnly'),
                        initial_transform=INIT, aff_metric='meansquares', syn_metric='meansquares',
                        multivariate_extras=extras, reg_iterations=(200, 120, 80, 40), aff_iterations=(500, 300, 100, 0), aff_shrink_factors=(6, 4, 2, 1), aff_smoothing_sigmas=(3, 2, 1, 0), flow_sigma=3, total_sigma=0,
                        grad_step=0.2, verbose=False, outprefix=f'{OUT}/syn_')
print('fwd', reg['fwdtransforms']); print('inv', reg['invtransforms'])
json.dump(dict(fwd=reg['fwdtransforms'], inv=reg['invtransforms'], d_origin=list(d_or), a_origin=list(a_or), res=RES, keys=keys),
          open(f'{OUT}/reg.json', 'w'))
# quick check: Dice per group, Allen warped into Duke space
Lw = ants.apply_transforms(fixed=to_img(Dr.astype(np.float32), (RES,) * 3, d_or), moving=to_img(Ar.astype(np.float32), (RES,) * 3, a_or),
                           transformlist=reg['fwdtransforms'], interpolator='nearestNeighbor').numpy().astype(int)
Li = ants.apply_transforms(fixed=to_img(Dr.astype(np.float32), (RES,) * 3, d_or), moving=to_img(Ar.astype(np.float32), (RES,) * 3, a_or),
                           transformlist=(INIT if isinstance(INIT, list) else [INIT]), interpolator='nearestNeighbor').numpy().astype(int)
def dice(a, b): return 2 * (a & b).sum() / max(1, a.sum() + b.sum())
for g in keys:
    ids = GROUPS[g]
    md = (Dr > 0) if ids is None else np.isin(Dr, ids)
    mi = (Li > 0) if ids is None else np.isin(Li, ids); mw = (Lw > 0) if ids is None else np.isin(Lw, ids)
    print(f'  {g:8s} Dice: affine (block-fit global) {dice(md, mi):.3f} -> SyN {dice(md, mw):.3f}', flush=True)
np.save(f'{OUT}/allen_in_duke_labels.npy', Lw)
