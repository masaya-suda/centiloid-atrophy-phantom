"""Online Resource 3, Fig. S1: medial temporal lobe in F0-F4 on four oblique-coronal slices perpendicular to the
hippocampal long axis (same slices as the MTA rating), plus CSF change at the hippocampal body.
Usage: python make_figS1_annals.py <model_v3 dir> <out.png>"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__)); from nii_min import load
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
from matplotlib import font_manager
fam = 'Arial' if any(f.name == 'Arial' for f in font_manager.fontManager.ttflist) else 'Liberation Sans'
plt.rcParams.update({'font.family': fam, 'font.size': 8})
M, out = sys.argv[1], sys.argv[2]
N = ['F0', 'F1', 'F2', 'F3', 'F4']
o = np.array([-90, -126, -72.])
TH = np.radians(37.0); NRM = np.array([0, np.cos(TH), -np.sin(TH)]); WUP = np.array([0, np.sin(TH), np.cos(TH)]); CEN = np.array([0.8, -20.0, -14.6])
XS = np.arange(55, -55.01, -0.25); VS = np.arange(20, -30.01, -0.25)   # radiological
TS = [(20, '1 amygdala'), (14, '2 amygdala +\nhippocampal head'), (8, '3 hippocampal\nhead'), (0, '4 hippocampal\nbody')]
def obl(vol, t):
    X, V = np.meshgrid(XS, VS)
    P = CEN + t * NRM + X[..., None] * np.array([1, 0, 0]) + V[..., None] * WUP
    return map_coordinates(vol, (P - o).transpose(2, 0, 1), order=1, mode='constant')
mri = {n: load(f'{M}/{n}/MRI_T1_SPGR_approx.nii.gz')[0] for n in N}
csf = {n: load(f'{M}/{n}/CSF_fraction.nii.gz')[0] for n in N}
EXT = [XS[0], XS[-1], VS[-1], VS[0]]
MM = 1 / 25.4
fig = plt.figure(figsize=(174 * MM, 92 * MM))
gs = fig.add_gridspec(5, 6, width_ratios=[1] * 5 + [0.06], wspace=0.04, hspace=0.06, left=0.12, right=0.92, top=0.94, bottom=0.01)
for r, (t, lab) in enumerate(TS + [(0, 'ΔCSF on F0\n(slice 4)')]):
    for k, n in enumerate(N):
        a = fig.add_subplot(gs[r, k])
        if r < 4:
            a.imshow(obl(mri[n], t), extent=EXT, cmap='gray', vmin=0, vmax=1700, aspect='equal')
        else:
            a.imshow(obl(mri['F0'], 0), extent=EXT, cmap='gray', vmin=0, vmax=1700, aspect='equal')
            if n != 'F0':
                d = np.ma.masked_less(obl(csf[n] - csf['F0'], 0), 0.02)
                im = a.imshow(d, extent=EXT, cmap='autumn_r', vmin=0, vmax=0.6, aspect='equal', interpolation='nearest')
        a.set_xticks([]); a.set_yticks([])
        if r == 0: a.set_title(n + (' (baseline)' if n == 'F0' else ''), fontsize=8)
        if k == 0: a.set_ylabel(lab, fontsize=7)
        if r == 0 and k == 0:
            for xt, tx in ((0.05, 'R'), (0.95, 'L')): a.text(xt, 0.93, tx, transform=a.transAxes, color='white', fontsize=7, fontweight='bold', ha='center', va='top')
cb = fig.add_subplot(gs[4, 5]); fig.colorbar(im, cax=cb); cb.tick_params(labelsize=6); cb.set_ylabel('CSF increase', fontsize=6)
fig.savefig(out, dpi=300)
