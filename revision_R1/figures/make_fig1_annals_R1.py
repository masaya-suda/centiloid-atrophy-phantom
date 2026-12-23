"""Fig. 1 (Annals, revision R1: 10-mm scale bars and lateral-ventricle label added): synthetic T1 MRI and CSF change. Usage: python make_fig1_annals_R1.py <model_v3 dir> <outdir>"""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'online_resource_2', '5_figures')); from nii_min import load
import numpy as np, matplotlib; from scipy.ndimage import map_coordinates; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
fam = 'Arial' if any(f.name == 'Arial' for f in font_manager.fontManager.ttflist) else 'Liberation Sans'
plt.rcParams.update({'font.family': fam, 'font.size': 8, 'ps.fonttype': 42, 'pdf.fonttype': 42})
M, out = sys.argv[1], sys.argv[2]
N = ['F0', 'F2', 'F4', 'C20', 'F4_V50']; LAB = ['F0 (baseline)', 'F2', 'F4', 'C20', 'F4_V50']
o = np.array([-90, -126, -72.])
mri = {n: load(f'{M}/{n}/MRI_T1_SPGR_approx.nii.gz')[0] for n in N}
csf = {n: load(f'{M}/{n}/CSF_fraction.nii.gz')[0] for n in N}
EXT_COR = [-90, 91, -72, 109]; EXT_AX = [-90, 91, -126, 91]
cor = lambda v, y: v[:, int(y - o[1]), :].T
ax_ = lambda v, z: v[:, :, int(z - o[2])].T

TH = np.radians(37.0); NRM = np.array([0, np.cos(TH), -np.sin(TH)]); WUP = np.array([0, np.sin(TH), np.cos(TH)]); CEN = np.array([0.8, -20.0, -14.6])
OXS = np.arange(50, 9.99, -0.25); OVS = np.arange(16, -20.01, -0.25)   # right MTL, radiological (lateral on image left)
def obl(vol, t=0.0):
    X, V = np.meshgrid(OXS, OVS)
    P = CEN + t * NRM + X[..., None] * np.array([1, 0, 0]) + V[..., None] * WUP
    return map_coordinates(vol, (P - o).transpose(2, 0, 1), order=1, mode='constant')
MM = 1 / 25.4
fig = plt.figure(figsize=(174 * MM, 122 * MM))
gs = fig.add_gridspec(3, 6, width_ratios=[1, 1, 1, 1, 1, 0.07], height_ratios=[1.0, 1.0, 1.25], wspace=0.04, hspace=0.06,
                      left=0.07, right=0.93, top=0.95, bottom=0.01)
VM = dict(cmap='gray', vmin=0, vmax=1700, origin='lower', interpolation='bilinear')
for k, n in enumerate(N):
    a = fig.add_subplot(gs[0, k]); a.imshow(cor(mri[n], -20), extent=EXT_COR, **VM); a.set_xlim(78, -78); a.set_ylim(-62, 97)
    a.set_title(LAB[k], fontsize=8); a.set_xticks([]); a.set_yticks([])
    if k == 0:
        for xt, tx in ((0.03, 'R'), (0.97, 'L')): a.text(xt, 0.97, tx, transform=a.transAxes, color='white', fontsize=7, fontweight='bold', ha='center', va='top')
    if k == 0:  # R1: scale bar and lateral-ventricle label
        a.plot([-58, -68], [-52, -52], color='white', lw=1.6, solid_capstyle='butt')
        a.annotate('LV', xy=(13, 25), xytext=(52, 62), color='white', fontsize=7, fontweight='bold', ha='center', va='center',
                   arrowprops=dict(arrowstyle='-', color='white', lw=0.7, shrinkA=1, shrinkB=0))
    if k == 0: a.set_ylabel('Coronal, y = −20 mm'); a.text(-0.16, 1.06, 'a', transform=a.transAxes, fontweight='bold', fontsize=10)
    b = fig.add_subplot(gs[1, k]); b.imshow(obl(mri[n]), cmap='gray', vmin=0, vmax=1700, extent=[OXS[0], OXS[-1], OVS[-1], OVS[0]], aspect='equal')
    b.set_xticks([]); b.set_yticks([])
    if k == 0: b.plot([22, 12], [-17.5, -17.5], color='white', lw=1.6, solid_capstyle='butt'); b.set_xlim(OXS[0], OXS[-1]); b.set_ylim(OVS[-1], OVS[0])
    if k == 0: b.set_ylabel('Right MTL, oblique\ncoronal (body)'); b.text(-0.16, 1.06, 'b', transform=b.transAxes, fontweight='bold', fontsize=10)
    c = fig.add_subplot(gs[2, k]); c.imshow(ax_(mri['F0'], 30), extent=EXT_AX, **VM)
    if n != 'F0':
        d = ax_(csf[n] - csf['F0'], 30); d = np.ma.masked_less(d, 0.02)
        im = c.imshow(d, extent=EXT_AX, origin='lower', cmap='autumn_r', vmin=0, vmax=0.6, interpolation='nearest')
    c.set_xlim(75, -75); c.set_ylim(-112, 78); c.set_xticks([]); c.set_yticks([])
    if k == 0: c.plot([-55, -65], [-104, -104], color='white', lw=1.6, solid_capstyle='butt')
    if k == 0: c.set_ylabel('ΔCSF fraction on F0\naxial, z = +30 mm'); c.text(-0.16, 1.03, 'c', transform=c.transAxes, fontweight='bold', fontsize=10)
cb = fig.add_subplot(gs[2, 5]); fig.colorbar(im, cax=cb); cb.set_ylabel('CSF fraction increase', fontsize=7); cb.tick_params(labelsize=7)
for ext in ('eps', 'png'):
    fig.savefig(f'{out}/Fig1.{ext}', dpi=600)
fig.savefig(f'{out}/Fig1_rgba.tif', dpi=600)
from PIL import Image
Image.open(f'{out}/Fig1_rgba.tif').convert('RGB').save(f'{out}/Fig1.tif', compression='tiff_lzw', dpi=(600, 600)); os.remove(f'{out}/Fig1_rgba.tif')
print('font', fam)
