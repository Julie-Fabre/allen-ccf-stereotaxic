"""Figure: stereotaxic grid in Allen coordinates, as a pure rotation vs as observed (angles exaggerated 3x)."""
import numpy as np, config
from plot_style import plt, panel
EX = 3.0
def grid(ax, cor, hor, title, letter):
    c, h = np.radians(cor * EX), np.radians(hor * EX); M = np.array([[1, np.tan(c)], [np.tan(h), 1]])
    for x in np.linspace(0, 4, 5):
        P = np.c_[np.full(2, x), [0, 3]] @ M.T; ax.plot(P[:, 0], P[:, 1], c='#0072B2', lw=1.2)
    for y in np.linspace(0, 3, 4):
        P = np.c_[[0, 4], np.full(2, y)] @ M.T; ax.plot(P[:, 0], P[:, 1], c='#E69F00', lw=1.2, ls='--')
    ax.set_xlim(-0.5, 5.0); ax.set_ylim(4.0, -1.6); ax.set_aspect('equal'); ax.axis('off'); ax.set_title(title, loc='left'); panel(ax, letter)
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.0))
grid(axs[0], 0, 0, 'Stereotaxic grid', 'a')
grid(axs[1], 4.5, -4.5, 'Pure rotation', 'b')
grid(axs[2], 4.5, -6.5, 'Observed (in-skull mean)', 'c')
axs[0].plot([], [], c='#0072B2', label='Coronal planes'); axs[0].plot([], [], c='#E69F00', ls='--', label='Horizontal planes')
axs[0].legend(loc='lower left', bbox_to_anchor=(0.0, -0.25), ncol=2)
axs[0].text(0, -0.35, 'anterior', fontsize=7, color='0.4'); axs[0].text(4, -0.35, 'posterior', fontsize=7, color='0.4', ha='right')
fig.tight_layout(); fig.savefig('figures/coronal_vs_horizontal.png'); print('ok')
