"""Figure: preview slices of the stereotaxic Allen atlas."""
import numpy as np, nibabel as nib, config
from plot_style import plt, panel
A = nib.load('../atlas/ccfv3_stereotaxic_inskull_mean_25um_annotation.nii.gz'); ann = np.asarray(A.dataobj); aff = A.affine
T = np.asarray(nib.load('../atlas/ccfv3_stereotaxic_inskull_mean_25um_template.nii.gz').dataobj).astype(float)
x0, y0, z0 = aff[:3, 3]; r = aff[0, 0]
def edges(L):
    e = np.zeros(L.shape, bool); e[:, 1:] |= L[:, 1:] != L[:, :-1]; e[1:, :] |= L[1:, :] != L[:-1, :]; return e & (L > 0)
def show(ax, img, lab, ext, title, xl, letter):
    ax.imshow(np.clip(img / 450, 0, 1), cmap='gray', extent=ext, origin='lower', aspect='equal')
    ov = np.zeros(lab.shape + (4,)); ov[edges(lab)] = [1, 0.8, 0.3, 0.55]; ax.imshow(ov, extent=ext, origin='lower', aspect='equal', interpolation='nearest')
    ax.set_title(title, loc='left'); ax.set_xlabel(xl); ax.set_ylabel('DV (mm)'); panel(ax, letter)
    ax.set_xticks(np.arange(np.ceil(ext[0]), ext[1] + 0.01, 2.0)); ax.set_yticks(np.arange(-7, 1, 1.0))
fig = plt.figure(figsize=(7.0, 5.0)); gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1])
i = int(round((1.0 - x0) / r))
ax = fig.add_subplot(gs[0, :]); show(ax, T[i].T, ann[i].T, [y0, y0 + r * (T.shape[1] - 1), z0, z0 + r * (T.shape[2] - 1)], 'Sagittal, ML +1.0 mm', 'AP (mm)', 'a')
ax.invert_xaxis(); ax.set_ylim(-7.2, 0.5); ax.axvline(0, c='#CC79A7', lw=0.6); ax.axhline(0, c='#CC79A7', lw=0.6)
for c, (yb, letter) in enumerate([(1.0, 'b'), (-1.8, 'c'), (-6.0, 'd')]):
    j = int(round((yb - y0) / r)); ax2 = fig.add_subplot(gs[1, c])
    show(ax2, T[:, j, :].T, ann[:, j, :].T, [x0, x0 + r * (T.shape[0] - 1), z0, z0 + r * (T.shape[2] - 1)], f'Coronal, AP {yb:+.1f} mm', 'ML (mm)', letter)
    ax2.set_ylim(-7.2, 0.5); ax2.set_xlim(-5.2, 5.2)
fig.tight_layout(); fig.savefig('figures/stereo_atlas_preview.png'); print('ok')
