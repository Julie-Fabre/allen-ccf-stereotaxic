"""Step 6. Average coronal/horizontal tilt profile of the two in-skull atlases (Duke: ANTs map, Perens: block fit),
smoothed over 0.75 mm, and its brain-wide mean. Writes avg_profile.json."""
import json, numpy as np
Dd = np.array(json.load(open('duke_ants/profile.json'))); Dd = Dd[np.argsort(Dd[:, 0])]
Pp = json.load(open('shear_profile.json'))['perens']
b = np.arange(3.0, -7.01, -0.25)
def sm(x, y, s=0.75):
    x, y = np.array(x), np.array(y); return np.array([np.sum(np.exp(-0.5 * ((x - c) / s) ** 2) * y) / np.sum(np.exp(-0.5 * ((x - c) / s) ** 2)) for c in x])
dc = np.interp(b, Dd[:, 0], sm(Dd[:, 0], Dd[:, 1])); dh = np.interp(b, Dd[:, 0], sm(Dd[:, 0], Dd[:, 2]))
pb = np.array(Pp['b']); pc = np.interp(b, pb, sm(pb, Pp['cor'])); ph = np.interp(b, pb, sm(pb, Pp['hor']))
ac, ah = (dc + pc) / 2, (dh + ph) / 2; m = float(ac.mean())
for name, sap, sdv in [('tilt after Toronto scaling (Trajectory Explorer, pixelmap)', 1.031, 0.885)]:
    print(f'mean coronal tilt {m:.2f} deg in the CCF; {name}: {np.degrees(np.arctan(np.tan(np.radians(m)) * sap / sdv)):.2f} deg')
json.dump(dict(b=b.tolist(), duke_cor=dc.tolist(), perens_cor=pc.tolist(), avg_cor=ac.tolist(), duke_hor=dh.tolist(),
               perens_hor=ph.tolist(), avg_hor=ah.tolist(), mean=m), open('avg_profile.json', 'w'))
