"""Plain publication-style defaults shared by the figure scripts."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 8,
    'axes.linewidth': 0.8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 8, 'axes.labelsize': 8,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'xtick.major.width': 0.8, 'ytick.major.width': 0.8,
    'legend.fontsize': 7, 'legend.frameon': False, 'lines.linewidth': 1.2, 'savefig.dpi': 300, 'savefig.bbox': 'tight'})
COL = {'avg': 'k', 'duke': '#E69F00', 'perens': '#0072B2', 'pax': '#A0522D', 'ibl': '#D55E00', 'single': '#CC79A7'}
def panel(ax, letter):
    ax.text(-0.08, 1.04, letter, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', ha='right')
