# Allen CCFv3 in stereotaxic coordinates

The Allen CCFv3 template and region labels, resampled so that the origin is bregma at the skull and distances are stereotaxic mm. Use it to read bregma coordinates for any Allen region directly, without applying a tilt and scaling yourself.

| File | Contents |
|---|---|
| `ccfv3_stereotaxic_25um_template.nii.gz` | Allen average template (uint16) |
| `ccfv3_stereotaxic_25um_annotation.nii.gz` | Allen region ids (uint32; same ids and structure tree as the Allen CCFv3 2017 annotation) |

Rebuild with [`analysis/build_stereo_atlas.py`](../analysis/build_stereo_atlas.py).

## Coordinates

- 25 µm isotropic. World axes are RAS in mm: x = right, y = anterior, z = up.
- The origin (0, 0, 0) is bregma at the skull surface, so depth below bregma is −z.
- Bregma is the standard estimate used by the planning tools: CCF 10 µm voxel ML 570.5, AP 520, DV 44.

## How it was made

Each stereotaxic point is mapped to the CCF, and Allen's template and labels are read there. The map combines:

- **Size:** Toronto in-skull MRI scaling (Qiu et al. 2018).
- **Shape:** the Duke in-skull MRI atlas (Mansour et al. 2025), mapped onto Allen non-rigidly (ANTs). Duke is used because it was built without Allen, so its shape is an independent measurement.
- **Tilt:** Duke is rotated by 1° so its average coronal tilt is 4.5°, the mean of Duke (5.5°) and Perens et al. 2023 (3.6°). The two disagree because bregma and lambda are hard to place, so we average them. Perens is used only for this tilt: its brains were registered to Allen when its template was built, so its shape is Allen's.
- **Bregma:** the standard estimate, as above.

## Checks

- **Bregma:** the origin maps to the standard bregma exactly.
- **Region centroids**, per hemisphere, map back to the Allen centroids within 13–94 µm.
- **Brain extent:** the brain spans about bregma +4.75 to −7.95 mm. These limits are where the Allen volume itself ends, at the olfactory bulb and the brainstem.
- **Dorsal brain surface:** about 0.3 mm below the skull plane at bregma, and 0.9 mm at lambda (ML 0.5 mm).

## Uncertainty

- **Shape:** comes from one in-skull atlas. Using the Duke–Perens mean shape instead moves points by a median of 0.11 mm (90th percentile 0.18 mm).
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
