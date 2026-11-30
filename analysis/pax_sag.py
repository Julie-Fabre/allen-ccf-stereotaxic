"""Paxinos sagittal plate -> Allen: extract outline + ventricles from the plate, register with a 2D affine
(rotation, AP/DV scale, shift) to the Allen sagittal slice at the same laterality, read the Paxinos grid angle.
usage: pax_sag.py page [page ...]"""
import sys, re, subprocess, numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from config import PAXINOS_PDF as ATL
DPI = 150; k = DPI / 72
A = np.load('cls_allen.npy')
def sdf(m): return (ndi.distance_transform_edt(~m) - ndi.distance_transform_edt(m)) * 0.025

def plate(page):
    png, htm = f'sag_plates/p{page}.png', f'sag_plates/p{page}.html'
    import os
    os.makedirs('sag_plates', exist_ok=True)
    if not os.path.exists(png): subprocess.run(['pdftoppm', '-r', str(DPI), '-png', '-f', str(page), '-l', str(page), '-singlefile', ATL, png[:-4]], check=True)
    if not os.path.exists(htm): subprocess.run(['pdftotext', '-bbox', '-f', str(page), '-l', str(page), ATL, htm], check=True)
    s = open(htm).read()
    W = [(float(a), float(b), float(c), float(d), t) for a, b, c, d, t in re.findall(r'xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">([^<]+)<', s)]
    lat = float(re.search(r'Lateral</word>\s*<word[^>]*>([\d.]+)', s).group(1))
    nums = [((x0 + x1) / 2, (y0 + y1) / 2, int(t)) for x0, y0, x1, y1, t in W if re.fullmatch(r'-?\d+', t)]
    ytop = min(y for x, y, v in nums); top = [(x, v) for x, y, v in nums if abs(y - ytop) < 3 and abs(v) < 10]
    xr = max(x for x, y, v in nums); right = [(y, v) for x, y, v in nums if abs(x - xr) < 3]
    ax = np.polyfit([v for x, v in top], [x for x, v in top], 1)          # x_pt = ax0*AP + ax1  (AP bregma, anterior +)
    ay = np.polyfit([v for y, v in right], [y for y, v in right], 1)      # y_pt = ay0*DV + ay1  (DV from bregma, ventral +)
    im = np.asarray(Image.open(png).convert('RGB')).astype(int); r, g, b = im[..., 0], im[..., 1], im[..., 2]
    line = (b > 170) & (b - r > 70) & (r < 170)                          # blue line art (solid + dashed + fills)
    vent = (b > 200) & (r < 60) & (g > 120) & (g < 200)                  # saturated blue ventricle fills
    vent = ndi.binary_opening(vent, iterations=2); lab, n = ndi.label(vent)
    sizes = np.bincount(lab.ravel()); keepv = np.isin(lab, np.where(sizes > 150)[0][1:]) if n else vent
    # frame (plate box) from ruler extents -> background = non-line pixels connected to the box's top/bottom bands
    x0 = int(min(x for x, v in top) * k) - 40; x1 = int(max(x for x, v in top) * k) + 40
    y0 = int(ytop * k) + 25; y1 = int(max(y for y, v in right) * k) + 40
    roi = np.zeros(line.shape, bool); roi[y0:y1, x0:x1] = True
    free = roi & ~ndi.binary_dilation(line, iterations=2)
    lab, n = ndi.label(free); bg_ids = set(np.unique(lab[y0 + 3, x0:x1])) | set(np.unique(lab[y1 - 3, x0:x1])); bg_ids.discard(0)
    bg = np.isin(lab, list(bg_ids))
    outline = line & ndi.binary_dilation(bg, iterations=4) & roi
    def to_mm(ij):                                                        # pixel (row, col) -> [AP_post, DV] mm
        xp, yp = ij[:, 1] / k, ij[:, 0] / k
        ap = (xp - ax[1]) / ax[0]; dv = (yp - ay[1]) / ay[0]; return np.c_[-ap, dv]
    O = to_mm(np.argwhere(outline)); V = to_mm(np.argwhere(keepv & ~ndi.binary_erosion(keepv)))
    return lat, O, V

def fit(lat, O, V, win=None):
    asl = A[:, :, int(round((5.7 + lat) / 0.025))].astype(int)
    So = sdf(ndi.binary_fill_holes(asl > 0)); Sv = sdf(np.isin(asl, [41, 42, 43]))
    if win is not None:
        O = O[(O[:, 0] >= win[0]) & (O[:, 0] <= win[1])]; V = V[(V[:, 0] >= win[0]) & (V[:, 0] <= win[1])]
    so, sv = O[::3], V[::2]
    FULL = __import__('os').environ.get('FULL') == '1'
    def model(p):
        th, sa, sd, ta, td, sh = p; c, s = np.cos(th), np.sin(th)
        return np.array([[c, -s], [s, c]]) @ np.array([[sa, sh if FULL else 0.0], [0.0, sd]]), np.array([ta, td])
    def res(p):
        M, t = model(p)
        ro = ndi.map_coordinates(So, ((so @ M.T + t) / 0.025).T, order=1, mode='nearest')
        rv = ndi.map_coordinates(Sv, ((sv @ M.T + t) / 0.025).T, order=1, mode='nearest') if len(sv) else np.zeros(0)
        return np.r_[ro, rv * np.sqrt(max(1, len(so) / max(1, len(sv))) * 0.5)]
    best = None
    for th0 in np.radians([-15, -5, 5, 15]):
        p0 = [th0, 0.95, 0.9, 5.3, 0.4, 0.0]
        s1 = least_squares(res, p0, loss='soft_l1', f_scale=0.2, x_scale=[0.01, 0.01, 0.01, 0.05, 0.05, 0.01])
        s2 = least_squares(res, s1.x, loss='soft_l1', f_scale=0.05, x_scale=[0.01, 0.01, 0.01, 0.05, 0.05, 0.01])
        if best is None or s2.cost < best.cost: best = s2
    M, t = model(best.x); v = M @ np.array([0.0, 1.0])
    ang = np.degrees(np.arctan2(v[0], v[1])); h = M @ np.array([1.0, 0.0]); hang = np.degrees(np.arctan2(h[1], h[0]))
    M_, t_ = M, t; ro = ndi.map_coordinates(So, ((so @ M.T + t) / 0.025).T, order=1, mode='nearest')
    return ang, np.median(np.abs(ro)) * 1000, best.x, len(so), len(sv), hang

if __name__ == '__main__':
    for page in [int(p) for p in sys.argv[1:]]:
        lat, O, V = plate(page)
        for name, win in [('whole', None), ('front (bregma > -1)', (-99, 1.0)), ('back (bregma < -4)', (4.0, 99))]:
            a, med, x, no, nv, hang = fit(lat, O, V, win)
            print(f'plate p{page} L{lat:.2f}  {name:22s} Paxinos coronal lines in Allen: {a:+5.1f} deg (horizontal lines {hang:+5.1f})  outline |r| {med:3.0f} um  scale AP {x[1]:.3f} DV {x[2]:.3f}  (pts {no}/{nv})', flush=True)
