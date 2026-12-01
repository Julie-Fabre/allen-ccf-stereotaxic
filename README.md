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
- **Shape and tilt:** the average of two in-skull MRI atlases.
- **Bregma:** the standard estimate.
- **Labels:** Allen's region ids, so Allen's structure tree works unchanged.

Files, coordinates, checks and licence (CC BY-NC-SA 4.0) are in [`atlas/README.md`](./atlas/README.md).



## Notes

- **Units.** Angles are measured in the Allen CCF before rescaling. Tools that tilt after rescaling need a larger number: tan(tool angle) = tan(Allen angle) × AP scale ÷ DV scale.
- **Scaling.** Duke agrees with the Toronto DV scaling (0.890 vs 0.885). Perens can't be used for size: its final registration to Allen leaves it at Allen's size.
- **Caveats.** There are only two in-skull datasets, both averages of adult C57BL/6 mice. Overall tilt is uncertain by about ±2°, depending on how bregma and lambda are placed. Individual animals vary by a few hundred µm.
- **Methods.** The in-skull atlases were registered to Allen in 3D using about 40 shared regions, with Duke also mapped non-rigidly (ANTs).


## License

- **Text and figures:** CC BY 4.0. The IBL panel is reproduced under CC BY 4.0.
- **Code:** MIT.
- **Stereotaxic atlas:** CC BY-NC-SA 4.0, for non-commercial research use only. It is derived from the Allen CCFv3 and the Duke DMBA.

See [`LICENSE`](./LICENSE).
