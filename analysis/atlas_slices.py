"""Shared sagittal-slice helpers for the overlay and grid figures (about 1 mm lateral).
Atlas frames are [AP, DV] mm with AP posterior-positive from bregma and DV positive down from the skull at bregma."""
import re, numpy as np, config
from scipy import ndimage as ndi
from PIL import Image
import pax_sag as PS
LAT = 0.96
BREGMA = np.array([5.20, 0.44])                    # standard bregma, Allen CCF mm [AP, DV]
SCALE = np.array([1.031, 0.885])                   # Toronto in-skull / Allen, [AP, DV]
COL = {'pax': '#F0E442', 'duke': '#E69F00', 'perens': '#56B4E9', 'single': '#CC79A7'}
PAGE = 136
tv = config.allen_template_25um()
IMG = np.clip(tv[:, :, int(round((5.7 + LAT) / 0.025))].T / 450, 0, 1)     # [DV, AP], 25 um, Allen CCF
def allen_at(ap, dv):
    """template intensity at Allen CCF mm (AP, DV)"""
    return ndi.map_coordinates(IMG, [dv / 0.025, ap / 0.025], order=1, mode='constant', cval=0)
def to_scaled(Y):
    """Allen CCF mm [AP, DV] -> scaled Allen frame (Toronto size, standard bregma at 0)"""
    return (Y - BREGMA) * SCALE
def from_scaled(Q):
    return Q / SCALE + BREGMA
def _edges(L):
    e = np.zeros(L.shape, bool); e[:, 1:] |= L[:, 1:] != L[:, :-1]; e[1:, :] |= L[1:, :] != L[:-1, :]
    return e & ndi.binary_dilation(L > 0)
def mri(key):
    """region boundaries P, outline O, ventricles V of an in-skull MRI atlas, in its own stereotaxic frame"""
    if key == 'duke':
        sl = np.load('cls_duke.npy')[:, :, int(round((5.6175 - LAT) / 0.03))].astype(int)
        to = lambda kk, jj: np.c_[11.9575 - 0.03 * jj, 8.0385 - 0.03 * kk]
    else:
        sl = np.load('cls_perens.npy')[:, :, int(round(227 + LAT / 0.025))].astype(int).T
        to = lambda dd, ii: np.c_[ii * 0.025 - 6.75, dd * 0.025 - 0.4]
    P =to(*np.nonzero(_edges(sl)))
    m = ndi.binary_fill_holes(sl > 0); O = to(*np.nonzero(m & ~ndi.binary_erosion(m)))
    m = np.isin(sl, [41, 42, 43]); V = to(*np.nonzero(m & ~ndi.binary_erosion(m)))
    return P, O, V
def paxinos():
    """line art P, outline O, ventricles V of the Franklin & Paxinos sagittal plate, in plate stereotaxic mm"""
    lat, O, V = PS.plate(PAGE)
    im = np.asarray(Image.open(f'sag_plates/p{PAGE}.png').convert('RGB')).astype(int); r, g, b = im[..., 0], im[..., 1], im[..., 2]
    line = (b > 170) & (b - r > 70) & (r < 170)
    s = open(f'sag_plates/p{PAGE}.html').read()
    W = [(float(a), float(bb), float(c), float(d), t) for a, bb, c, d, t in re.findall(r'xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">([^<]+)<', s)]
    nums = [((x0 + x1) / 2, (y0 + y1) / 2, int(t)) for x0, y0, x1, y1, t in W if re.fullmatch(r'-?\d+', t)]
    ytop = min(y for x, y, v in nums); top = [(x, v) for x, y, v in nums if abs(y - ytop) < 3 and abs(v) < 10]
    xr = max(x for x, y, v in nums); right = [(y, v) for x, y, v in nums if abs(x - xr) < 3]
    ax_ = np.polyfit([v for x, v in top], [x for x, v in top], 1); ay_ = np.polyfit([v for y, v in right], [y for y, v in right], 1)
    k = 150 / 72; rr, cc = np.nonzero(line)
    P = np.c_[-((cc / k - ax_[1]) / ax_[0]), (rr / k - ay_[1]) / ay_[0]]
    P = P[(P[:, 0] > -6) & (P[:, 0] < 9) & (P[:, 1] > -0.5) & (P[:, 1] < 7.5)]
    return P, O, V
