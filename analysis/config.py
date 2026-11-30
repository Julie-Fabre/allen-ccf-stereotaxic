"""Where the input data live. Set these environment variables, or edit the defaults."""
import os
# BrainGlobe atlases (allen_mouse_25um_v1.2, perens_stereotaxic_mri_mouse_25um_v1.0), e.g. via `brainglobe install`
BG = os.path.expanduser(os.environ.get('BRAINGLOBE_DIR', '~/.brainglobe')) + '/'
# Duke DMBA files: DMBA_RCCF_labels_M4D.raw, DMBA_RCCF_labels_lookup.txt (see README for where to get them)
DUKE = os.path.expanduser(os.environ.get('DUKE_DIR', 'data/duke')) + '/'
# Your own copy of Franklin & Paxinos, The Mouse Brain in Stereotaxic Coordinates, 3rd ed. (PDF; not distributed here)
PAXINOS_PDF = os.path.expanduser(os.environ.get('PAXINOS_PDF', 'data/MouseBrainAtlasLoRes.pdf'))
FIG = 'figures'; os.makedirs(FIG, exist_ok=True)
def allen_template_25um():
    import tifffile, numpy as np
    return tifffile.imread(BG + 'allen_mouse_25um_v1.2/reference.tiff').astype(np.float32)   # [AP, DV, ML], 25 um
