# The Allen CCF is not a stereotaxic atlas

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24667254.svg)](https://doi.org/10.5281/zenodo.24667254)

Probe-planning tools (Neuropixels Trajectory Explorer, Pinpoint, HERBS, pixelmap) work in the Allen CCF, but the CCF isn't in stereotaxic space. It has no bregma or lambda, it is about 13% taller in DV than a live brain, and it isn't levelled on bregma and lambda, so its coronal planes are tilted relative to stereotaxic ones. The tools correct for this with a scaling and a tilt. This repository measures that tilt against brains imaged inside the skull, and provides a stereotaxic version of the Allen atlas.

## What's here

- **[A stereotaxic Allen atlas](./atlas):** the Allen CCFv3 template and region labels resampled into bregma coordinates (25 µm, NIfTI).
- **Recommended values** for tools that apply a scaling and a tilt (below).
- **[The analysis code](./analysis)** behind all numbers and figures.

## Stereotaxic Allen atlas

<img src="./images/stereo_atlas_preview.png" width="100%">

*Sagittal (a) and coronal (b–d) slices of the stereotaxic atlas, with Allen region outlines. Coordinates are mm from bregma at the skull; the pink lines in (a) mark bregma.*

The Allen CCFv3 template and labels, resampled so that the origin is bregma at the skull and distances are stereotaxic mm.

- **Scaling:** in-skull MRI (Toronto, Qiu et al. 2018).
- **Shape:** the Duke in-skull MRI atlas.
- **Tilt:** 4.5°, the mean of the Duke and Perens in-skull atlases.
- **Bregma:** the standard estimate.
- **Labels:** Allen's region ids, so Allen's structure tree works unchanged.

Files, coordinates, checks and licence (CC BY-NC-SA 4.0) are in [`atlas/README.md`](./atlas/README.md).

## Recommended values

> - **Bregma:** the standard estimate (CCF 10 µm voxel ML 570.5, AP 520, DV 44).
> - **Scaling:** Toronto MRI (AP 1.031, ML 0.952, DV 0.885).
> - **Tilt:** **4.5° measured in the Allen CCF.**
>   - Pinpoint (tilts before rescaling): 4.5°
>   - Trajectory Explorer and pixelmap (tilt after rescaling): 5.3°
> - **Best of all:** check against your own histology (planned vs reconstructed probe tracks).

## What the references show

<img src="./images/overlay_allen.png" width="60%">

*Each atlas rotated and scaled onto the Allen template, fitted on the forebrain and midbrain (bregma +3.5 to −4 mm). The box and grid are the atlas's own stereotaxic frame (1 mm), drawn as they land on Allen. The angle is driven mostly by the brain's long axis, so it reflects the horizontal tilt more than the coronal tilt. Paxinos doesn't match behind bregma −4, because its tilt changes along the brain. Sagittal, about 1 mm lateral.*


<img src="./images/tilt_summary.png" width="100%">

*Tilt of stereotaxic coronal (a) and horizontal (b) planes relative to the Allen CCF, measured in CCF units before rescaling. Coronal: positive means the ventral end of the plane lies further posterior in Allen. Horizontal: negative means the plane rises going posterior. Paxinos: median of five sagittal plates; the band spans the middle three. IBL: mean of 99 probes; the bar spans the lab means. Curves smoothed over 0.75 mm.*

- **In-skull MRI atlases:** [Duke](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042906/) and [Perens](https://doi.org/10.1007/s12021-023-09623-9), both levelled on bregma and lambda from micro-CT. Their coronal planes are tilted 4.5° to Allen on average (Duke 5.5°, Perens 3.6°). Perens is used for this overall tilt only, because its final registration to Allen gives it Allen's shape. Duke's shape at that mean tilt (black curve; used for the atlas) runs from about 6° at the front to 3° in the hindbrain.
- **IBL probe tracks:** about 5° at bregma −2, with large variation between probes and labs ([IBL et al. 2025, figure 2f](https://elifesciences.org/articles/100840)).
- **Franklin & Paxinos sagittal plates:** similar at the front, decreasing to about −5° by bregma −7.

<img src="./images/grid_summary.png" width="100%">

*Each reference's 1 mm stereotaxic grid (solid: coronal planes; dashed: horizontal planes) and brain outline on the same Allen sagittal slice (0.96 mm lateral). Scale bar: 2 mm.*

## Coronal vs horizontal planes

<img src="./images/coronal_vs_horizontal.png" width="100%">

*Stereotaxic grid drawn in Allen coordinates (sagittal view, anterior left). Angles are exaggerated 3× so the difference is visible.*

If Allen were simply rotated, the stereotaxic grid would turn rigidly. Instead it is a slight parallelogram:

- **Vertical lines** (coronal planes) lean about 4.5°. They set how a vertical probe drifts in AP with depth: about 0.4 mm at 5 mm.
- **Horizontal lines** slope about 8° on average, about 13° at the front and 3° in the hindbrain. They set depth errors away from bregma.


## Notes

- **Units.** Angles are measured in the Allen CCF before rescaling. Tools that tilt after rescaling need a larger number: tan(tool angle) = tan(Allen angle) × AP scale ÷ DV scale.
- **Scaling.** Duke agrees with the Toronto DV scaling (0.890 vs 0.885). Perens can't be used for size: its final registration to Allen leaves it at Allen's size.
- **Caveats.** There are only two in-skull datasets, both averages of adult C57BL/6 mice. Overall tilt is uncertain by about ±2°, depending on how bregma and lambda are placed. Individual animals vary by a few hundred µm.
- **Methods.** The in-skull atlases were registered to Allen in 3D using about 40 shared regions, with Duke also mapped non-rigidly (ANTs). The Paxinos sagittal plates (lateral 0.48–1.44 mm) were fitted in 2D with a tilt that varies smoothly along AP. Details are in [`analysis/`](./analysis); the Paxinos atlas is copyrighted and not included.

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
- **Stereotaxic atlas:** CC BY-NC-SA 4.0, for non-commercial research use only. It is derived from the Allen CCFv3 and the Duke DMBA.

See [`LICENSE`](./LICENSE).
