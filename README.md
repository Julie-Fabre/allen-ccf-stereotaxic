# The Allen CCF is not a stereotaxic atlas

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24667254.svg)](https://doi.org/10.5281/zenodo.24667254)

Probe-planning tools (Neuropixels Trajectory Explorer, Pinpoint, HERBS, pixelmap) work in the Allen CCF. The CCF isn't stereotaxic:

- it has no bregma or lambda,
- it is about 13% taller in DV than a brain in the skull,
- it isn't levelled on bregma and lambda, so its coronal planes are tilted relative to stereotaxic ones.

The tools correct for this with a scaling and a tilt, but the tilt has been a guess. This repository measures it against brains imaged inside the skull, recommends values, and provides the Allen atlas already in stereotaxic coordinates, so you can read off bregma coordinates directly.

## What's here

- **[A stereotaxic Allen atlas](./atlas):** Allen CCFv3 template and region labels in bregma coordinates (25 µm, NIfTI).
- **Recommended values** for tools that apply a scaling and a tilt (below).
- **[Analysis code](./analysis)** for every number and figure.

## Recommended values

> - **Bregma:** the standard estimate (CCF 10 µm voxel ML 570.5, AP 520, DV 44).
> - **Scaling:** Toronto MRI (AP 1.031, ML 0.952, DV 0.885).
> - **Tilt:** **4.5° measured in the Allen CCF.**
>   - Pinpoint (tilts before rescaling): 4.5°
>   - Trajectory Explorer and pixelmap (tilt after rescaling): 5.3°
> - **Best of all:** check against your own histology (planned vs reconstructed probe tracks).

## Stereotaxic Allen atlas

<img src="./images/stereo_atlas_preview.png" width="100%">

*Sagittal (a) and coronal (b–d) slices of the stereotaxic atlas, with Allen region outlines. Coordinates are mm from bregma at the skull; the pink lines in (a) mark bregma.*

The origin is bregma at the skull, distances are stereotaxic mm, and the labels are Allen's region ids, so Allen's structure tree works unchanged. Details are in [`atlas/README.md`](./atlas/README.md).

## Where the numbers come from

The aim is to use only references that measured the brain independently of Allen. Anything registered to Allen inherits Allen's shape, so comparing it with Allen would be circular.

| Reference | What it is | Used for |
|---|---|---|
| [Duke DMBA](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042906/) | MRI of brains in the skull, levelled on bregma and lambda from micro-CT. Built without Allen. | Shape and tilt |
| [Perens et al.](https://doi.org/10.1007/s12021-023-09623-9) | MRI of brains in the skull, levelled on bregma and lambda from CT. But each brain was registered to Allen when the template was built, so its shape and size are Allen's. | Tilt only |
| [Toronto MRI](https://www.nature.com/articles/s41467-018-04921-2) (Qiu et al.) | MRI of brains in the skull. | Size (scaling) |
| [IBL probe tracks](https://elifesciences.org/articles/100840) | Planned vs histology-reconstructed tracks. | Check |
| Franklin & Paxinos | Drawn sections from one brain. | Check |

**Tilt:** Duke's coronal planes are tilted 5.5° to Allen on average and Perens' 3.6°. They differ because bregma and lambda are hard to place, so we use their mean, **4.5°**. IBL tracks give about 5° at bregma −2.

**Shape:** the tilt isn't quite the same everywhere. Duke, set to the 4.5° mean, goes from about 6° at the front to 3° in the hindbrain. The atlas uses this. Paxinos agrees at the front but drifts to about −5° by bregma −7.

<img src="./images/overlay_allen.png" width="60%">

*How far each atlas is from Allen. Each one is rotated and scaled onto the Allen template (fitted on bregma +3.5 to −4 mm). The box and grid are its own stereotaxic frame (1 mm), drawn where they land on Allen. The angle mostly follows the brain's long axis, so it reflects the horizontal tilt more than the coronal tilt (see below). Sagittal, about 1 mm lateral.*

<img src="./images/tilt_summary.png" width="100%">

*Tilt of stereotaxic coronal (a) and horizontal (b) planes relative to the Allen CCF, in CCF units. Coronal: positive means the ventral end of the plane lies further posterior in Allen. Horizontal: negative means the plane rises going posterior. Black: Duke's shape at the mean tilt, used for the atlas. Paxinos: median of five sagittal plates; the band spans the middle three. IBL: mean of 99 probes; the bar spans the lab means. Curves smoothed over 0.75 mm.*

<img src="./images/grid_summary.png" width="100%">

*Each reference's 1 mm stereotaxic grid (solid: coronal planes; dashed: horizontal planes) and brain outline on the same Allen sagittal slice (0.96 mm lateral). Scale bar: 2 mm.*

## Coronal vs horizontal planes

<img src="./images/coronal_vs_horizontal.png" width="100%">

*Stereotaxic grid drawn in Allen coordinates (sagittal view, anterior left). Angles exaggerated 3×.*

Allen isn't just rotated relative to stereotaxic space; the grid is a slight parallelogram:

- **Coronal planes** (vertical lines) lean about 4.5°. This sets how far a vertical probe drifts in AP with depth: about 0.4 mm at 5 mm. This is the tilt the tools use.
- **Horizontal planes** slope about 8° on average (13° at the front, 3° in the hindbrain). This sets depth errors away from bregma, and is why whole-brain overlays look more rotated than 4.5°.

## Notes

- **Units.** Angles are measured in the Allen CCF before rescaling. Tools that tilt after rescaling need a larger number: tan(tool angle) = tan(Allen angle) × AP scale ÷ DV scale.
- **Caveats.** Only two in-skull datasets, both averages of adult C57BL/6 mice. Overall tilt is uncertain by about ±2°. Individual animals vary by a few hundred µm.
- **Methods.** Duke and Perens were registered to Allen in 3D using about 40 shared regions; Duke was also mapped non-rigidly (ANTs). Paxinos sagittal plates (lateral 0.48–1.44 mm) were fitted in 2D with a tilt that varies smoothly along AP. Details in [`analysis/`](./analysis); the Paxinos atlas is copyrighted and not included.

## How to cite

> Fabre J. *The Allen CCF is not a stereotaxic atlas: tilt and scaling between the Allen CCF and stereotaxic coordinates.* Zenodo. https://doi.org/10.5281/zenodo.24667254

Please also cite the sources:
- [Wang et al. 2020](https://doi.org/10.1016/j.cell.2020.04.007) (Allen CCFv3)
- [Mansour et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042906/) (Duke DMBA)
- [Perens et al. 2023](https://doi.org/10.1007/s12021-023-09623-9)
- [Qiu et al. 2018](https://www.nature.com/articles/s41467-018-04921-2)
- [IBL et al. 2025](https://elifesciences.org/articles/100840)

## License

- **Text and figures:** CC BY 4.0. The IBL panel is reproduced under CC BY 4.0.
- **Code:** MIT.
- **Stereotaxic atlas:** CC BY-NC-SA 4.0, non-commercial research use only. Derived from the Allen CCFv3 and the Duke DMBA.

See [`LICENSE`](./LICENSE).
