# The Allen CCF is not a stereotaxic atlas

<<<<<<< HEAD
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24667254.svg)](https://doi.org/10.5281/zenodo.24667254)

Probe-planning tools (Neuropixels Trajectory Explorer, Pinpoint, HERBS, pixelmap) work in the Allen CCF. But the CCF isn't in stereotaxic space, so a target planned in Allen can land in the wrong place.

## The problem

<img src="./images/overlay_allen.png" width="60%">
=======
Probe-planning tools (Neuropixels Trajectory Explorer, Pinpoint, HERBS, pixelmap) work in the Allen CCF, but the CCF isn't in stereotaxic space. It has no bregma or lambda, it is about 13% taller in DV than a live brain, and it isn't levelled on bregma and lambda, so its coronal planes are tilted relative to stereotaxic ones. The tools correct for this with a scaling and a tilt. This repository measures that tilt against brains imaged inside the skull, and provides a stereotaxic version of the Allen atlas.


- **[An approximated stereotaxic Allen atlas](./atlas):** the Allen CCFv3 template and region labels resampled into bregma coordinates (25 µm, NIfTI).
- **[The analysis code](./analysis)** 
>>>>>>> 92a9e733137d15cf922df86ba831738e0668a21d

*Stereotaxic atlases fitted onto the Allen template. The box and grid are each atlas's own stereotaxic frame (1 mm), drawn where they land on Allen. Fitted on bregma +3.5 to −4 mm; sagittal, about 1 mm lateral.*

Fitted onto Allen, stereotaxic atlases are rotated by 4–12°. The difference has three parts: **tilt**, **bregma** and **size**.

## Breakdown

### Tilt

Allen isn't levelled on bregma and lambda. Relative to stereotaxic space it isn't simply rotated; the grid is a slight parallelogram:

- **Coronal planes** lean about **4.5°**. This sets how far a vertical probe drifts in AP with depth: about 0.4 mm at 5 mm. This is the tilt planning tools correct.
- **Horizontal planes** slope about 8°. This sets depth errors away from bregma, and is why the overlays above look rotated by more than 4.5°.

<img src="./images/coronal_vs_horizontal.png" width="100%">

*Stereotaxic grid drawn in Allen coordinates (sagittal view, anterior left). Angles exaggerated 3×.*

The tilt also changes along the brain: about 6° at the front and 3° in the hindbrain.

<img src="./images/tilt_summary.png" width="100%">

*Tilt of stereotaxic coronal (a) and horizontal (b) planes relative to the Allen CCF, in CCF units. Coronal: positive means the ventral end of the plane lies further posterior in Allen. Horizontal: negative means the plane rises going posterior. Black: used for the atlas. Paxinos: median of five sagittal plates; the band spans the middle three. IBL: mean of 99 probes; the bar spans the lab means. Curves smoothed over 0.75 mm.*

| Reference | Coronal tilt |
|---|---|
| Duke in-skull MRI | 5.5° on average |
| Perens in-skull MRI | 3.6° on average |
| IBL probe tracks ([figure 2f](https://elifesciences.org/articles/100840)) | about 5° at bregma −2 |
| Franklin & Paxinos sagittal plates | about 5° at the front, drifting to −5° by bregma −7 |

<img src="./images/grid_summary.png" width="100%">

*Each reference's 1 mm stereotaxic grid (solid: coronal planes; dashed: horizontal planes) and brain outline on the same Allen sagittal slice (0.96 mm lateral). Scale bar: 2 mm.*

### Bregma

The CCF has no skull, so it has no bregma. The tools use a standard estimate: CCF 10 µm voxel ML 570.5, AP 520, DV 44. Published estimates differ by up to about 0.5 mm in AP (Duke's bregma, for example, sits 0.44 mm further forward on the brain). A bregma error shifts every target by the same amount; no tilt can fix it.

### Size

The Allen brain is about 13% taller in DV than a brain in the skull, 3% shorter in AP and 5% wider in ML. The Toronto in-skull MRI scaling corrects this (AP 1.031, ML 0.952, DV 0.885; Qiu et al. 2018). Duke agrees in DV (0.890).

### Individual animals

Brains differ by a few hundred µm from animal to animal, whatever reference you use.

## How to fix it

**1. Use the stereotaxic Allen atlas.** Allen's template and region labels, already in bregma coordinates. It includes the tilt, bregma and size corrections, and how the tilt changes along the brain. [`atlas/`](./atlas)

<img src="./images/stereo_atlas_preview.png" width="100%">

*Sagittal (a) and coronal (b–d) slices of the stereotaxic atlas, with Allen region outlines. Coordinates are mm from bregma at the skull; the pink lines in (a) mark bregma.*

<<<<<<< HEAD
**2. Or set a single tilt and scaling in your planning tool.**

> - **Bregma:** the standard estimate (CCF 10 µm voxel ML 570.5, AP 520, DV 44).
> - **Scaling:** Toronto MRI (AP 1.031, ML 0.952, DV 0.885).
> - **Tilt:** **4.5° measured in the Allen CCF.**
>   - Pinpoint (tilts before rescaling): 4.5°
>   - Trajectory Explorer and pixelmap (tilt after rescaling): 5.3°

This lands within a median of 0.15 mm of the atlas (90th percentile 0.24 mm, largest at the front), less than the variation between animals.

**3. Best of all, check against your own histology.** Compare planned and reconstructed probe tracks, and adjust bregma, scaling and tilt to match.

### Why these values

Only references that measured the brain independently of Allen are used. Anything registered to Allen inherits Allen's shape, so comparing it with Allen would be circular.

| Reference | What it is | Used for |
|---|---|---|
| [Duke DMBA](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042906/) | MRI of brains in the skull, levelled on bregma and lambda from micro-CT. Built without Allen. | Tilt, and the atlas's shape |
| [Perens et al.](https://doi.org/10.1007/s12021-023-09623-9) | MRI of brains in the skull, levelled on bregma and lambda from CT. Its brains were registered to Allen when the template was built, so its shape and size are Allen's. | Tilt only |
| [Toronto MRI](https://www.nature.com/articles/s41467-018-04921-2) | MRI of brains in the skull. | Size |
| [IBL probe tracks](https://elifesciences.org/articles/100840) | Planned vs histology-reconstructed tracks. | Check |
| Franklin & Paxinos | Drawn sections from one brain. | Check |
=======
The Allen CCFv3 template and labels, resampled so that the origin is bregma at the skull and distances are stereotaxic mm.

- **Scaling:** in-skull MRI (Toronto, Qiu et al. 2018).
- **Shape and tilt:** the average of two in-skull MRI atlases.
- **Bregma:** the standard estimate.
- **Labels:** Allen's region ids, so Allen's structure tree works unchanged.

Files, coordinates, checks and licence (CC BY-NC-SA 4.0) are in [`atlas/README.md`](./atlas/README.md).

>>>>>>> 92a9e733137d15cf922df86ba831738e0668a21d

- **Tilt = 4.5°:** the mean of Duke (5.5°) and Perens (3.6°). They differ because bregma and lambda are hard to place on a skull, so neither is clearly better. Overall tilt is uncertain by about ±2°.
- **Atlas shape = Duke:** Duke is the only in-skull atlas built without Allen, so it is the only one whose shape tells us something. It is rotated by 1° to match the 4.5° mean.
- **Bregma = standard:** it is what the planning tools already use, so the atlas and the tools agree.

## Notes

- **Units.** Angles are measured in the Allen CCF before rescaling. Tools that tilt after rescaling need a larger number: tan(tool angle) = tan(Allen angle) × AP scale ÷ DV scale.
<<<<<<< HEAD
- **Caveats.** Only two in-skull datasets, both averages of adult C57BL/6 mice.
- **Methods.** Duke and Perens were registered to Allen in 3D using about 40 shared regions; Duke was also mapped non-rigidly (ANTs). Paxinos sagittal plates (lateral 0.48–1.44 mm) were fitted in 2D with a tilt that varies smoothly along AP. Details in [`analysis/`](./analysis); the Paxinos atlas is copyrighted and not included.
=======
- **Scaling.** Duke agrees with the Toronto DV scaling (0.890 vs 0.885). Perens can't be used for size: its final registration to Allen leaves it at Allen's size.
- **Caveats.** There are only two in-skull datasets, both averages of adult C57BL/6 mice. Overall tilt is uncertain by about ±2°, depending on how bregma and lambda are placed. Individual animals vary by a few hundred µm.
- **Methods.** The in-skull atlases were registered to Allen in 3D using about 40 shared regions, with Duke also mapped non-rigidly (ANTs).
>>>>>>> 92a9e733137d15cf922df86ba831738e0668a21d


## License

- **Text and figures:** CC BY 4.0. The IBL panel is reproduced under CC BY 4.0.
- **Code:** MIT.
- **Stereotaxic atlas:** CC BY-NC-SA 4.0, non-commercial research use only. Derived from the Allen CCFv3 and the Duke DMBA.

See [`LICENSE`](./LICENSE).
