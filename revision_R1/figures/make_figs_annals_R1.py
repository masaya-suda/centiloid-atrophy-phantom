"""Annals of Nuclear Medicine figures 2-3 (revision R1: SD error bars in Fig. 2b; mean slopes printed in Fig. 3) from the saved result tables (Online Resources 1-2).
Usage: python make_figs_annals_R1.py <CL_by_tracer.csv> <multi_anatomy_slopes.csv> <spm25_noisyT1_slopes_5anat.csv> <outdir>
Fonts: Arial if installed, otherwise the metric-compatible Liberation Sans."""
import sys, csv, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
fam = 'Arial' if any(f.name == 'Arial' for f in font_manager.fontManager.ttflist) else 'Liberation Sans'
plt.rcParams.update({'font.family': fam, 'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5, 'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': 0.7, 'ps.fonttype': 42, 'pdf.fonttype': 42, 'axes.unicode_minus': True})
clt, multi, spm, out = sys.argv[1:5]
MM = 1 / 25.4
C = {0: '#3B6BA5', 25: '#D5762F', 100: '#B03A3E'}
MK = {0: 'o', 25: '^', 100: 's'}
R = list(csv.DictReader(open(clt)))
M = {(r['tracer'], r['FWHM'], r['cW'], r['CL']): r for r in csv.DictReader(open(multi))}
S = {(r['tracer'], r['CL']): r for r in csv.DictReader(open(spm))}
NAT = ['v3', 's04', 's05', 's06', 's18']; SP = ['ref', 's04', 's05', 's06', 's18']
def light(h, f=0.5):
    import matplotlib.colors as mc
    r = np.array(mc.to_rgb(h)); return tuple(r + (1 - r) * f)
def save(fig, name):
    fig.savefig(f'{out}/{name}.eps')
    fig.savefig(f'{out}/{name}.png', dpi=600)
    fig.savefig(f'{out}/{name}_rgba.tif', dpi=600)
    from PIL import Image
    im = Image.open(f'{out}/{name}_rgba.tif').convert('RGB'); im.save(f'{out}/{name}.tif', compression='tiff_lzw', dpi=(600, 600))
    import os; os.remove(f'{out}/{name}_rgba.tif')
# ---------- Fig. 2
fig, ax = plt.subplots(1, 2, figsize=(174 * MM, 72 * MM), gridspec_kw=dict(width_ratios=[1.05, 1]))
a = ax[0]
for CL in (0, 25, 100):
    rr = [r for r in R if r['tracer'] == 'flutemetamol' and r['FWHM'] == '6' and r['cW'] == '2.0' and r['ROI'] == 'CTX'
          and r['anchor_CL'] == str(CL) and r['condition'] in ('F1', 'F2', 'F3', 'F4', 'C10', 'C15', 'C20')]
    rr.sort(key=lambda r: float(r['CTX_GM_loss_pct']))
    x = np.array([float(r['CTX_GM_loss_pct']) for r in rr]); y = np.array([float(r['dCL']) for r in rr])
    foc = np.array([r['condition'].startswith('F') for r in rr])
    p = np.polyfit(x, y, 1); print('Fig2a', CL, round(p[0], 3))
    lab = f'{CL} CL (slope {p[0]:.2f})'.replace('-', '−')
    a.plot([0, 21], np.polyval(p, [0, 21]), color=C[CL], lw=0.9, label=lab)
    a.scatter(x[foc], y[foc], s=16, color=C[CL], marker='o', zorder=3, lw=0)
    a.scatter(x[~foc], y[~foc], s=18, color=C[CL], marker='s', zorder=3, lw=0)
    if CL == 100:  # label each condition once, below the 100-CL points
        for xi, yi, r in zip(x, y, rr):
            a.annotate(r['condition'], (xi, yi), xytext=(0, -7.5), textcoords='offset points', ha='center', va='top', fontsize=6.5, color='0.25')
a.axhline(0, color='0.6', lw=0.6); a.set_xlim(0, 21); a.set_ylim(-33, 1.5); a.set_xticks([0, 5, 10, 15, 20])
a.set_xlabel('GM loss within CTX (%)'); a.set_ylabel('ΔCL relative to F0')
leg1 = a.legend(frameon=False, loc='lower left'); a.add_artist(leg1)
h1 = a.scatter([], [], s=16, marker='o', color='0.35'); h2 = a.scatter([], [], s=18, marker='s', color='0.35')
a.legend([h1, h2], ['F1–F4 (focal)', 'C10–C20 (global)'], frameon=False, loc='upper right')
a.text(-0.16, 1.02, 'a', transform=a.transAxes, fontweight='bold', fontsize=10)
a = ax[1]
for i, CL in enumerate((0, 25, 100)):
    vn = [float(M[('flutemetamol', '6', '2.0', str(CL))][d]) for d in NAT]
    vs = [float(S[('flutemetamol', str(CL))][d]) for d in SP]
    jit = np.linspace(-0.08, 0.08, 5)
    a.scatter(i - 0.17 + jit, vn, s=14, color=C[CL], marker=MK[CL], zorder=3, lw=0)
    a.scatter(i + 0.17 + jit, vs, s=14, facecolor='white', edgecolor=C[CL], marker=MK[CL], lw=0.9, zorder=3)
    a.hlines(np.mean(vn), i - 0.29, i - 0.05, color='k', lw=1.1); a.hlines(np.mean(vs), i + 0.05, i + 0.29, color='k', lw=1.1)
    a.errorbar(i - 0.17, np.mean(vn), yerr=np.std(vn, ddof=1), fmt='none', ecolor='k', elinewidth=0.8, capsize=2.5, capthick=0.8, zorder=4)
    a.errorbar(i + 0.17, np.mean(vs), yerr=np.std(vs, ddof=1), fmt='none', ecolor='k', elinewidth=0.8, capsize=2.5, capthick=0.8, zorder=4)
    print('Fig2b', CL, round(np.mean(vn), 2), round(np.mean(vs), 2))
a.set_xticks(range(3)); a.set_xticklabels(['0 CL', '25 CL', '100 CL']); a.set_ylabel('Slope (CL per 1% GM loss)')
a.set_ylim(-1.75, 0); a.axhline(0, color='0.6', lw=0.6)
a.scatter([], [], s=14, color='0.35', label='Native space, fixed VOI'); a.scatter([], [], s=14, facecolor='white', edgecolor='0.35', label='SPM25 standard space')
a.plot([], [], color='k', lw=1.1, label='Five-anatomy mean ± SD'); a.legend(frameon=False, loc='lower left')
a.text(-0.2, 1.02, 'b', transform=a.transAxes, fontweight='bold', fontsize=10)
fig.tight_layout(); save(fig, 'Fig2'); plt.close(fig)
# ---------- Fig. 3
TR = [('PiB', '[¹¹C]PiB'), ('flutemetamol', '[¹⁸F]flutemetamol'), ('florbetaben', '[¹⁸F]florbetaben'), ('florbetapir', '[¹⁸F]florbetapir')]
fig, ax = plt.subplots(figsize=(129 * MM, 78 * MM))
for j, CL in enumerate((25, 100)):
    for i, (t, lab) in enumerate(TR):
        x0 = i + (j - 0.5) * 0.36
        vn = [float(M[(t, '6', '2.0', str(CL))][d]) for d in NAT]; vs = [float(S[(t, str(CL))][d]) for d in SP]
        ax.scatter(x0 - 0.07 + np.linspace(-0.04, 0.04, 5), vn, s=7, color=light(C[CL]), lw=0, marker=MK[CL], zorder=1)
        ax.errorbar(x0 - 0.07, np.mean(vn), yerr=np.std(vn, ddof=1), fmt=MK[CL], ms=4.5, color=C[CL], capsize=2, lw=0.9)
        ax.errorbar(x0 + 0.07, np.mean(vs), yerr=np.std(vs, ddof=1), fmt=MK[CL], ms=4.5, mfc='white', color=C[CL], capsize=2, lw=0.9)
        fmtv = lambda v: f'{v:.2f}'.replace('-', '−')
        ax.annotate(fmtv(np.mean(vn)), (x0 - 0.07, np.mean(vn) - np.std(vn, ddof=1)), xytext=(0, -3), textcoords='offset points', ha='center', va='top', fontsize=6.5, color=C[CL])
        ax.annotate(fmtv(np.mean(vs)), (x0 + 0.07, np.mean(vs) + np.std(vs, ddof=1)), xytext=(0, 3), textcoords='offset points', ha='center', va='bottom', fontsize=6.5, color=C[CL])
ax.set_xticks(range(4)); ax.set_xticklabels([l for _, l in TR]); ax.set_ylabel('Slope (CL per 1% GM loss)'); ax.set_ylim(-2.0, 0)
ax.axhline(0, color='0.6', lw=0.6)
for CL in (25, 100): ax.scatter([], [], s=16, color=C[CL], marker=MK[CL], label=f'{CL} CL')
ax.errorbar([], [], yerr=[], fmt='o', ms=4.5, color='0.35', label='Native, mean ± SD (dots: anatomies)')
ax.errorbar([], [], yerr=[], fmt='o', ms=4.5, mfc='white', color='0.35', label='SPM25 standard space, mean ± SD')
ax.legend(frameon=False, loc='lower left', fontsize=6.8, ncol=1)
fig.tight_layout(); save(fig, 'Fig3'); plt.close(fig)
print('font', fam)
