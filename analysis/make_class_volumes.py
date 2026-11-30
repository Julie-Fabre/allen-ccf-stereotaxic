"""Step 1. Shared region classes for Allen, Perens and Duke, and the files the fits need:
  allen_cls_sdf50.npy   Allen class signed-distance maps (50 um)
  tgt_perens.npy, tgt_duke.npy   boundary points [AP posterior +, DV ventral +, ML (mm), class] in each atlas's own frame
  cls_allen.npy, cls_perens.npy, cls_duke.npy   class label volumes (for the ANTs registration and the figures)"""
import csv, numpy as np, tifffile
from scipy import ndimage as ndi
from config import BG, DUKE
st = list(csv.DictReader(open(BG + 'perens_stereotaxic_mri_mouse_25um_v1.0/structures.csv')))
ACR = {r['acronym']: int(r['id']) for r in st}
PATH = {int(r['id']): [int(v) for v in r['structure_id_path'].strip('/').split('/')] for r in st}
C = [('hippocampus', 'CA SUB ProS', ['hippocampus']),
     ('DG', 'DG', ['dentate gyrus of hippocampus', 'stratum granulosum of hippocampus']),
     ('ENT', 'ENT', ['cerebral cortex: entorhinal cortex']),
     ('amygdala', 'sAMY LA BLA BMA PA COA PAA', ['amygdala']),
     ('OB', 'MOB AOB', ['olfactory bulbs']),
     ('CP', 'CP', ['striatum']), ('ACB', 'ACB', ['nucleus accumbens']), ('OT', 'OT', ['olfactory tubercle']),
     ('LSX', 'LSX', ['lateral septum']), ('MS', 'MS', ['medial septum']), ('GP', 'GPe GPi', ['globus pallidus']),
     ('BST', 'BST', ['bed nucleus of stria terminalis']),
     ('cortex', 'CTXpl CTXsp', ['cerebral cortex: frontal lobe', 'cerebral cortex: occipital lobe', 'cerebral cortex: parieto-temporal lobe']),
     ('MBO', 'MBO', ['mammillary bodies']), ('HY', 'HY', ['hypothalamus']), ('TH', 'TH', ['thalamus']),
     ('SC', 'SCs SCm', ['colliculus: superior']), ('IC', 'IC', ['colliculus: inferior']), ('PAG', 'PAG', ['periaqueductal grey']),
     ('IPN', 'IPN', ['interpedunclar nucleus']), ('MB', 'MB', ['midbrain']),
     ('PG', 'PG', ['pontine nucleus']), ('SOC', 'SOC', ['superior olivary complex']), ('P', 'P', ['pons']),
     ('IO', 'IO', ['inferior olivary complex']), ('CU', 'CU', ['cuneate nucleus']), ('MY', 'MY', ['medulla']),
     ('CBX', 'CBX', ['cerebellar cortex']),
     ('cc', 'cc', ['corpus callosum']), ('ac', 'aco act', ['anterior commissure: pars anterior', 'anterior commissure: pars posterior']),
     ('int', 'int', ['internal capsule']), ('cpd', 'cpd', ['cerebral peduncle']), ('fi', 'fi', ['fimbria']),
     ('opt', 'opt', ['optic tract']), ('fr', 'fr', ['fasciculus retroflexus']), ('mtt', 'mtt', ['mammilothalamic tract']),
     ('py', 'py', ['corticospinal tract/pyramids']), ('scp', 'scp', ['cerebellar peduncle: superior']),
     ('mcp', 'mcp', ['cerebellar peduncle: middle']), ('icp', 'icp', ['cerebellar peduncle: inferior']),
     ('VL', 'VL', ['lateral ventricle']), ('V3', 'V3', ['third ventricle']), ('V4', 'V4', ['fourth ventricle']), ('AQ', 'AQ', ['cerebral aqueduct'])]
NC = len(C) + 1   # class 0 = whole-brain outline
def cls_of_path(p):
    for c, (_, acr, _) in enumerate(C):
        if any(ACR[a] in p for a in acr.split()): return c + 1
    return 0
def allen_lut(ids):
    return {int(i): (cls_of_path(PATH[int(i)]) if int(i) in PATH else 0) for i in ids}
def apply(vol, lut):
    u, inv = np.unique(vol, return_inverse=True)
    return np.array([lut.get(int(x), 0) for x in u], np.uint8)[inv].reshape(vol.shape)
def bpoints(cls, brain, coords_fn, n=20000, seed=0):
    rng = np.random.default_rng(seed); out = []
    for c in range(NC):
        m = ndi.binary_fill_holes(brain) if c == 0 else cls == c
        b = np.argwhere(m & ~ndi.binary_erosion(m))
        if len(b) == 0: continue
        if len(b) > n: b = b[rng.choice(len(b), n, replace=False)]
        out.append(np.c_[coords_fn(b), np.full(len(b), c)])
    return np.vstack(out).astype(np.float32)
def labelled(a, cl):
    cl = cl.copy(); cl[(a > 0) & (cl == 0)] = 255; return cl
if __name__ == '__main__':
    # Allen
    a = tifffile.imread(BG + 'allen_mouse_25um_v1.2/annotation.tiff'); cl = apply(a, allen_lut(np.unique(a)))
    np.save('cls_allen.npy', labelled(a, cl))
    a2, cl2 = a[::2, ::2, ::2], cl[::2, ::2, ::2]
    sdf = np.zeros((NC,) + cl2.shape, np.float16)
    mk = lambda m: (ndi.distance_transform_edt(~m) - ndi.distance_transform_edt(m)) * 0.05
    sdf[0] = mk(ndi.binary_fill_holes(a2 > 0))
    for c in range(1, NC): sdf[c] = mk(cl2 == c)
    np.save('allen_cls_sdf50.npy', sdf); print('allen done')
    # Perens (skull-derived stereotaxic frame; bregma at voxel y=270, i.e. AP 6.75 mm; skull plane z=16)
    a = tifffile.imread(BG + 'perens_stereotaxic_mri_mouse_25um_v1.0/annotation.tiff'); cl = apply(a, allen_lut(np.unique(a)))
    np.save('tgt_perens.npy', bpoints(cl, a > 0, lambda b: b * 0.025)); np.save('cls_perens.npy', labelled(a, cl)); print('perens done')
    # Duke DMBA (world origin = bregma; LPS mm; read at 30 um)
    name = 'duke'
    if True:
        DL = DUKE
        rows = [l.split('\t') for l in open(DL + 'DMBA_RCCF_labels_lookup.txt', encoding='latin-1').read().split('\n')]
        roi2sid, parent = {}, {}
        for r in rows:
            if len(r) > 18 and r[17] not in ('', 'NaN') and r[17].lstrip('-').isdigit():
                sid = int(r[17]); parent[sid] = int(r[18]) if r[18].lstrip('-').isdigit() else None
                if r[0].isdigit():
                    roi2sid[int(r[0])] = sid
                    ov = {'STRd': 'CP', 'cc': 'cc', 'OB': 'MOB'}.get(r[13])
                    if ov: roi2sid[int(r[0])] = ACR[ov]
        def resolve(sid):
            k = 0
            while sid is not None and sid < 0 and k < 20: sid = parent.get(sid); k += 1
            return sid
        v = np.fromfile(DL + 'DMBA_RCCF_labels_M4D.raw', dtype='<u2').reshape(600, 1260, 750)[::2, ::2, ::2]
        lut = {}
        for roi in np.unique(v):
            sid = resolve(roi2sid.get(int(roi))); lut[int(roi)] = cls_of_path(PATH[sid]) if sid in PATH else 0
        cl = apply(v, lut); cl[(v > 0) & (cl == 0)] = 255
        np.save('cls_duke.npy', cl)
        f = lambda b: np.c_[11.9575 - 0.030 * b[:, 1], 8.0385 - 0.030 * b[:, 0], 5.6175 - 0.030 * b[:, 2]]
        np.save('tgt_duke.npy', bpoints(cl, v > 0, f)); print('duke done')
