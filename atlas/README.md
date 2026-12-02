# Allen CCFv3 in stereotaxic coordinates (Duke shape, in-skull mean tilt)

The Allen CCFv3 average template and annotation, resampled into stereotaxic coordinates.

| File | Contents |
|---|---|
| `ccfv3_stereotaxic_25um_template.nii.gz` | Allen average template (uint16) |
| `ccfv3_stereotaxic_25um_annotation.nii.gz` | Allen CCFv3 region ids (uint32; same ids and structure tree as the Allen CCFv3 2017 annotation) |

To rebuild them, run with [`analysis/build_stereo_atlas.py`](../analysis/build_stereo_atlas.py).

## Coordinates

- 25 µm isotropic. World axes are RAS in mm: x = right, y = anterior, z = up.
- The origin (0, 0, 0) is bregma at the skull surface, so depth below bregma is −z.
- Bregma is the standard estimate used by the planning tools: CCF 10 µm voxel ML 570.5, AP 520, DV 44.
- Size is the Toronto MRI scaling (Qiu et al. 2018).

## How it was made

Each stereotaxic voxel is mapped to CCF, then Allen's template and labels are read there. The map is:

- **Shape:** the Duke DMBA in-skull MRI atlas (Mansour et al. 2025), registered to Allen non-rigidly (ANTs, about 40 shared regions), rescaled to the Toronto size and aligned to the standard bregma.
- **Tilt:** rotated by −1.05° about bregma so that its brain-wide mean coronal tilt is 4.5° in CCF units. That is the mean overall tilt of Duke (5.5°) and Perens et al. 2023 (3.6°). Perens is used for overall tilt only: its final registration to Allen leaves it with Allen's shape and size.

## Checks

- **Bregma:** the origin maps to the standard bregma exactly.
- **Region centroids**, per hemisphere, map back to the Allen centroids within 13–94 µm.
- **Brain extent:** the brain spans about bregma +4.75 to −7.95 mm. These limits are where the Allen volume itself ends, at the olfactory bulb and the brainstem.
- **Dorsal brain surface:** about 0.3 mm below the skull plane at bregma, and 0.9 mm at lambda (ML 0.5 mm).

## Uncertainty

- **Shape:** it rests on one in-skull atlas. A version built from the mean of Duke and Perens differs by a median of 0.11 mm (90th percentile 0.18 mm).
- **Overall tilt:** uncertain by about ±2°, depending on how bregma and lambda are placed.
- **Bregma:** published estimates differ by up to about 0.5 mm in AP.
- **Individual animals** differ by a few hundred µm. Check against your own histology.

## License and citation

Released under **CC BY-NC-SA 4.0**, for non-commercial research use only.

- **Why this licence:** it is derived from the Allen Mouse Brain CCFv3, which the Allen Institute allows to be used and redistributed for research and non-commercial purposes, with citation (see the [Allen Institute terms of use](https://alleninstitute.org/terms-of-use/)). It is also derived from the Duke DMBA (CC BY-NC-SA 4.0).
- **Please cite:**
  - this repository: https://doi.org/10.5281/zenodo.24667254
  - Wang et al. 2020 (Allen CCFv3), https://doi.org/10.1016/j.cell.2020.04.007
  - Mansour et al. 2025 (Duke DMBA)
  - Perens et al. 2023
  - Qiu et al. 2018
- **Endorsement:** not produced or endorsed by the Allen Institute.
