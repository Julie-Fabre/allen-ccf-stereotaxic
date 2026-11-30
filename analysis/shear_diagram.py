import numpy as np, matplotlib, config; matplotlib.use('Agg'); import matplotlib.pyplot as plt
EX = 3.0                                     # angles drawn 3x larger so the difference is visible
def grid(ax, cor, hor, title, sub):
    c, h = np.radians(cor * EX), np.radians(hor * EX)
    # map (x = AP posterior +, y = depth down +): vertical lines lean by c, horizontal lines slope by h
    M = np.array([[1, np.tan(c)], [np.tan(h), 1]])
    for x in np.linspace(0, 4, 5):
        P = np.c_[np.full(2, x), [0, 3]] @ M.T; ax.plot(P[:, 0], P[:, 1], c='#2a7fb8', lw=2)
    for y in np.linspace(0, 3, 4):
        P = np.c_[[0, 4], np.full(2, y)] @ M.T; ax.plot(P[:, 0], P[:, 1], c='#c98a00', lw=2, ls='--')
    ax.set_title(title, fontsize=11, loc='left'); ax.text(0, 4.25, sub, fontsize=9, color='#444', va='top')
    ax.set_xlim(-0.6, 5.2); ax.set_ylim(4.6, -1.9); ax.set_aspect('equal'); ax.axis('off')
fig, axs = plt.subplots(1, 3, figsize=(13, 3.9))
grid(axs[0], 0, 0, 'Stereotaxic grid', 'vertical lines = coronal planes\nhorizontal lines = horizontal planes')
grid(axs[1], 4.5, -4.5, 'If Allen were just rotated', 'both sets of lines tilt\nby the same angle')
grid(axs[2], 4.5, -6.5, 'What we see (in-skull average)', 'vertical lines lean ~4.5°\nhorizontal lines slope ~6–7° (~10° at the front)')

axs[0].text(-0.5, -0.35, 'anterior', fontsize=8, color='#888'); axs[0].text(3.6, -0.35, 'posterior', fontsize=8, color='#888')
fig.text(0.01, 0.01, 'Stereotaxic grid drawn in Allen coordinates (sagittal view). Angles drawn 3× larger than real so the difference is visible.', fontsize=8, color='#555')
fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig('figures/coronal_vs_horizontal.png', dpi=140); print('ok')
