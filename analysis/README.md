# Analysis

Code behind the numbers and figures in the main page. Run everything from this folder.

## Inputs

| Data | Where to get it | Set |
|---|---|---|
| Allen CCFv3 (25 µm annotation + reference) and Perens stereotaxic MRI atlas (25 µm) | [BrainGlobe](https://brainglobe.info): `brainglobe install -a allen_mouse_25um` and `-a perens_stereotaxic_mri_mouse_25um` | `BRAINGLOBE_DIR` (default `~/.brainglobe`) |
| Duke DMBA labels: `DMBA_RCCF_labels_M4D.raw` and `DMBA_RCCF_labels_lookup.txt` | [CIVMImageSpace](https://civmimagespace.civm.duhs.duke.edu/) (Mansour et al. 2025); also mirrored for BrainGlobe's `duke_mouse` atlas | `DUKE_DIR` (default `data/duke`) |
| Franklin & Paxinos, *The Mouse Brain in Stereotaxic Coordinates*, 3rd ed. (PDF) | Your own copy (copyrighted; not included) | `PAXINOS_PDF` |

Paths are read in [`config.py`](./config.py).

## Steps

| Step | Script | Output |
|---|---|---|
| 1. Shared region classes, boundary points, label volumes | `make_class_volumes.py` | `allen_cls_sdf50.npy`, `tgt_*.npy`, `cls_*.npy` |
| 2. 3D block-wise affine fits of each in-skull atlas to Allen | `python multi_tilt.py perens 0.6`, `python multi_tilt.py duke 0.6` | `tilt_*_0.6.json` |
| 3. Coronal / horizontal tilt along AP from the block fits | `shear_profile.py` | `shear_profile.json` |
| 4. Duke non-rigid map (ANTs SyN, started from the block fit) | `ants_duke.py`, then `ants_duke_export.py` | `duke_ants/` (transforms, 100 µm lookup grids, `profile.json`) |
| 5. Franklin & Paxinos sagittal plates, smooth 2D fit along AP | `FULL=1 python pax_sag_smooth.py 132 134 136 138 140` | `pax_smooth_*.json` |
| 6. In-skull average profile and its brain-wide mean | `avg_profile.py` | `avg_profile.json` |
| 7. Size-normalised mean transform vs a single tilt | `mean_transform.py` | printed comparison |
| 8. Duke-shape map rotated to the mean in-skull tilt (4.5°) | `duke_levelled.py` | `duke_levelled_profile.json` |
| 9. Allen CCFv3 resampled into stereotaxic space with that map | `build_stereo_atlas.py`, then `check_stereo_atlas.py`, `stereo_atlas_fig.py` | `../atlas/*.nii.gz` |
| Figures | `summary_fig.py`, `grid_fig.py`, `shear_diagram.py`, `overlay_fig.py` (slice helpers in `atlas_slices.py`) | `figures/` |

Steps 2, 4 and 5 take a few minutes each. To redraw the figures without rerunning them, copy the files in [`results/`](./results) here (and `results/duke_ants_profile.json` to `duke_ants/profile.json`). `grid_fig.py` and `mean_transform.py` also need the Duke lookup grids from step 4 and the label volumes from step 1.

## Conventions

- Angles are measured in the Allen CCF as published (before any rescaling). Coronal: + means the ventral end of a stereotaxic coronal plane lies further posterior in Allen. Horizontal: − means a stereotaxic horizontal plane rises going posterior.
- Bregma AP is positive anterior. DV is positive ventral, from the skull at bregma.
- Perens: bregma at template voxel y = 270 (AP 6.75 mm), skull plane z = 16 (Perens et al. 2023). Duke: the volume's world origin is bregma (Mansour et al. 2025).
