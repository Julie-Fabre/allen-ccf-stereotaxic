"""Figure (in the style of the original AtlasScaling overlay): each atlas rotated and scaled onto the Allen template
(fitted on the forebrain and midbrain, bregma +3.5 to -4 mm), with its own stereotaxic frame and 1 mm grid drawn
tilted, and the rotation angle written on it. Allen is shown in its own (CCF) axes. Sagittal, ~1 mm lateral."""
import re, json, numpy as np, config
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from PIL import Image
from plot_style import plt, panel
import pax_sag as PS
LAT = 0.96
A = np.load('cls_allen.npy'); asl = A[:, :, int(round((5.7 + LAT) / 0.025))].astype(int)
def sdf(m): return (ndi.distance_transform_edt(~m) - ndi.distance_transform_edt(m)) * 0.025
So = sdf(ndi.binary_fill_holes(asl > 0)); Sv = sdf(np.isin(asl, [41, 42, 43]))
tv = config.allen_template_25um(); img = tv[:, :, int(round((5.7 + LAT) / 0.025))].T
def fit(O, V, win=(-3.5, 4.0)):
    """rotation + AP/DV scale + shift, atlas [AP posterior +, DV] mm -> Allen [AP, DV] mm, on outline + ventricles"""
    o = O[(O[:, 0] >= win[0]) & (O[:, 0] <= win[1])][::2]; v = V[(V[:, 0] >= win[0]) & (V[:, 0] <= win[1])]
    def model(p):
        th, sa, sd, ta, td = p; c, s = np.cos(th), np.sin(th); return np.array([[c, -s], [s, c]]) @ np.diag([sa, sd]), np.array([ta, td])
    def res(p):
        M, t = model(p)
        r1 = ndi.map_coordinates(So, ((o @ M.T + t) / 0.025).T, order=1, mode='nearest')
        r2 = ndi.map_coordinates(Sv, ((v @ M.T + t) / 0.025).T, order=1, mode='nearest') if len(v) else np.zeros(0)
        return np.r_[r1, r2 * np.sqrt(max(1, len(o) / max(1, len(v))) * 0.5)]
    best = None
    for th0 in np.radians([-15, -5, 5, 15]):
        s1 = least_squares(res, [th0, 0.95, 1.05, 5.3, 0.4], loss='soft_l1', f_scale=0.2, x_scale=[.01, .01, .01, .05, .05])
        s2 = least_squares(res, s1.x, loss='soft_l1', f_scale=0.05, x_scale=[.01, .01, .01, .05, .05])
        if best is None or s2.cost < best.cost: best = s2
    return model(best.x), np.degrees(best.x[0])
# --- Paxinos plate: line art + outline/ventricle points, in plate stereotaxic mm (AP posterior +, DV) ---
page = 136
lat, O, V = PS.plate(page)
im = np.asarray(Image.open(f'sag_plates/p{page}.png').convert('RGB')).astype(int); r, g, b = im[..., 0], im[..., 1], im[..., 2]
line = (b > 170) & (b - r > 70) & (r < 170)
s = open(f'sag_plates/p{page}.html').read()
W = [(float(a), float(bb), float(c), float(d), t) for a, bb, c, d, t in re.findall(r'xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">([^<]+)<', s)]
nums = [((x0 + x1) / 2, (y0 + y1) / 2, int(t)) for x0, y0, x1, y1, t in W if re.fullmatch(r'-?\d+', t)]
ytop = min(y for x, y, v in nums); top = [(x, v) for x, y, v in nums if abs(y - ytop) < 3 and abs(v) < 10]
xr = max(x for x, y, v in nums); right = [(y, v) for x, y, v in nums if abs(x - xr) < 3]
ax_ = np.polyfit([v for x, v in top], [x for x, v in top], 1); ay_ = np.polyfit([v for y, v in right], [y for y, v in right], 1)
k = 150 / 72; rr, cc = np.nonzero(line)
pax_pts = np.c_[-((cc / k - ax_[1]) / ax_[0]), (rr / k - ay_[1]) / ay_[0]]
pax_pts = pax_pts[(pax_pts[:, 0] > -6) & (pax_pts[:, 0] < 9) & (pax_pts[:, 1] > -0.5) & (pax_pts[:, 1] < 7.5)]
# --- MRI atlases: outline + region boundaries + ventricles, in their own stereotaxic mm (AP posterior +, depth) ---
def edges(L):
    e = np.zeros(L.shape, bool); e[:, 1:] |= L[:, 1:] != L[:, :-1]; e[1:, :] |= L[1:, :] != L[:-1, :]; return e & ndi.binary_dilation(L > 0)
def mri(key):
    if key == 'duke':
        sl = np.load('cls_duke.npy')[:, :, int(round((5.6175 - LAT) / 0.03))].astype(int)    # [k, j]
        to = lambda kk, jj: np.c_[11.9575 - 0.03 * jj, 8.0385 - 0.03 * kk]
        kk, jj = np.nonzero(edges(sl)); P = to(kk, jj)
        m = ndi.binary_fill_holes(sl > 0); kk, jj = np.nonzero(m & ~ndi.binary_erosion(m)); O = to(kk, jj)
        m = np.isin(sl, [41, 42, 43]); kk, jj = np.nonzero(m & ~ndi.binary_erosion(m)); V = to(kk, jj)
    else:
        sl = np.load('cls_perens.npy')[:, :, int(round(227 + LAT / 0.025))].astype(int)     # [AP, DV]
        to = lambda ii, dd: np.c_[ii * 0.025 - 6.75, dd * 0.025 - 0.4]
        ii, dd = np.nonzero(edges(sl)); P = to(ii, dd)
        m = ndi.binary_fill_holes(sl > 0); ii, dd = np.nonzero(m & ~ndi.binary_erosion(m)); O = to(ii, dd)
        m = np.isin(sl, [41, 42, 43]); ii, dd = np.nonzero(m & ~ndi.binary_erosion(m)); V = to(ii, dd)
    return P, O, V
PANELS = [('Franklin & Paxinos (sagittal plate)', pax_pts, O, V, '#E69F00', 0.15)]
for key, nm, col in [('duke', 'Duke MRI', '#56B4E9'), ('perens', 'Perens MRI', '#F0E442')]:
    P, Om, Vm = mri(key); PANELS.append((nm, P, Om, Vm, col, 0.7))
fig, axs = plt.subplots(3, 1, figsize=(5.2, 8.6))
for n, (ax, (title, P, Of, Vf, col, ms)) in enumerate(zip(axs, PANELS)):
    (M, t), ang = fit(Of, Vf)
    tf = lambda X: X @ M.T + t
    ax.imshow(np.clip(img / 450, 0, 1), cmap='gray', extent=[0, 13.2, 8.0, 0], vmin=-0.05, vmax=1.05)
    Q = tf(P); ax.scatter(Q[:, 0], Q[:, 1], s=ms, c=col, lw=0, rasterized=True)
    # the atlas's own stereotaxic frame and 1 mm grid (bregma AP +5..-8.5, depth 0..7), tilted with the fit
    for a in np.arange(-5, 9.01, 1.0):
        L = tf(np.c_[[a, a], [0, 7]]); ax.plot(L[:, 0], L[:, 1], c=col, lw=0.4, alpha=0.7)
    for d in np.arange(0, 7.01, 1.0):
        L = tf(np.c_[[-5, 9], [d, d]]); ax.plot(L[:, 0], L[:, 1], c=col, lw=0.4, alpha=0.7)
    Fr = tf(np.array([[-5, 0], [9, 0], [9, 7], [-5, 7], [-5, 0]])); ax.plot(Fr[:, 0], Fr[:, 1], c=col, lw=1.2)
    B = tf(np.array([[0, 0], [0, 7]])); ax.plot(B[:, 0], B[:, 1], c=col, lw=1.4); ax.text(B[0, 0], B[0, 1] - 0.15, 'bregma', color=col, fontsize=7, ha='center')
    ax.text(0.99, 1.0, f'rotated by {abs(ang):.0f}°', transform=ax.transAxes, ha='right', va='bottom', color='k', fontsize=9, fontweight='bold')
    ax.set_xlim(-0.6, 13.8); ax.set_ylim(8.4, -1.4); ax.set_aspect('equal'); ax.axis('off'); ax.set_title(f'{title} on Allen', loc='left'); panel(ax, 'abc'[n])
    print(f'{title}: rotation {ang:+.1f} deg')
fig.tight_layout(); fig.savefig('figures/overlay_allen.png'); print('ok')
