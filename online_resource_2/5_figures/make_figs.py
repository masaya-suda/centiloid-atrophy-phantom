"""Publication figures 2-4 (300 dpi, 170 mm wide) from the saved result files."""
import json, csv, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = '<WORK>/'
OUT = H + 'figs/'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8,
                     'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.linewidth': 0.7, 'savefig.dpi': 300})
MM = 1 / 25.4
C = {0: '#4C72B0', 25: '#DD8452', 100: '#C44E52'}
ANAT = ['../v3', 's04', 's05', 's06', 's18']; ALAB = ['Baseline', 'S04', 'S05', 'S06', 'S18']
nat = json.load(open(H + 'anat/slopes_all.json'))
spm = json.load(open(H + 'anat/noise_eval/spm_slopes_all.json')); SA = ['ref', 's04', 's05', 's06', 's18']
A, B = 121.42, -121.16

def dcl_points(D, f=6, cW=2.0, CL=25):
    R = json.load(open(H + ('v3' if D == '../v3' else 'anat/' + D) + '/native_components.json'))
    loss = {n: 100 * (1 - R[n]['CTX_GM_ml'] / R['F0']['CTX_GM_ml']) for n in R}
    s = lambda n, cT: (cT * R[n][f'{f}|cer|CTX'] + R[n][f'{f}|cbl|CTX'] + cW * R[n][f'{f}|wm|CTX']) / \
                      (cT * R[n][f'{f}|cer|WC'] + R[n][f'{f}|cbl|WC'] + cW * R[n][f'{f}|wm|WC'])
    t = (CL - B) / A; lo, hi = 0, 40
    for _ in range(80):
        x = (lo + hi) / 2
        lo, hi = (x, hi) if s('F0', x) < t else (lo, x)
    cs = ['F1', 'F2', 'F3', 'F4', 'C10', 'C15', 'C20']
    return np.array([loss[n] for n in cs]), np.array([A * (s(n, x) - s('F0', x)) for n in cs]), cs

# ---------------- Figure 2
fig, ax = plt.subplots(1, 2, figsize=(170 * MM, 70 * MM), gridspec_kw=dict(width_ratios=[1.05, 1]))
a = ax[0]
for CL in (0, 25, 100):
    x, y, cs = dcl_points('../v3', CL=CL); p = np.polyfit(x, y, 1)
    a.plot([0, 21], np.polyval(p, [0, 21]), color=C[CL], lw=0.9, alpha=0.8)
    a.scatter(x[:4], y[:4], s=16, color=C[CL], marker='o', zorder=3, label=f'{CL} CL (slope {p[0]:.2f})')
    a.scatter(x[4:], y[4:], s=18, color=C[CL], marker='s', zorder=3)
a.axhline(0, color='0.6', lw=0.6); a.set_xlim(0, 21); a.set_xlabel('GM loss within CTX (%)'); a.set_ylabel('ΔCL relative to F0')
a.set_title('a  Baseline anatomy, fixed native VOI', loc='left', fontweight='bold')
a.legend(frameon=False, loc='lower left'); a.text(20.5, -2, 'circles F1–F4\nsquares C10–C20', ha='right', va='top', fontsize=6.5, color='0.35')
a = ax[1]; xs = np.arange(3)
for i, CL in enumerate((0, 25, 100)):
    k = f'flutemetamol|6|2.0|{CL}'
    vn = [nat[d][k]['slope'] for d in ANAT]; vs = [spm[d][k]['slope'] for d in SA]
    jit = np.linspace(-0.08, 0.08, 5)
    a.scatter(i - 0.17 + jit, vn, s=12, color=C[CL], zorder=3)
    a.scatter(i + 0.17 + jit, vs, s=12, facecolor='white', edgecolor=C[CL], lw=0.9, zorder=3)
    a.hlines(np.mean(vn), i - 0.29, i - 0.05, color='k', lw=1.1); a.hlines(np.mean(vs), i + 0.05, i + 0.29, color='k', lw=1.1)
a.set_xticks(xs); a.set_xticklabels(['0 CL', '25 CL', '100 CL']); a.set_ylabel('Slope (CL per 1% GM loss)')
a.set_ylim(-1.75, 0); a.axhline(0, color='0.6', lw=0.6)
a.scatter([], [], s=12, color='0.3', label='native space'); a.scatter([], [], s=12, facecolor='white', edgecolor='0.3', label='SPM25 standard space')
a.plot([], [], color='k', lw=1.1, label='five-anatomy mean'); a.legend(frameon=False, loc='lower left')
a.set_title('b  Five anatomies', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(OUT + 'Figure2.png'); fig.savefig(OUT + 'Figure2.tif', pil_kwargs={'compression': 'tiff_lzw'}); plt.close(fig)

# ---------------- Figure 3
rows = list(csv.DictReader(open(H + 'v3/pet_results_long.csv')))
fig, ax = plt.subplots(1, 2, figsize=(170 * MM, 68 * MM))
a = ax[0]
for cond, mk in (('F4', 'o'), ('C20', 's')):
    pts = sorted((float(r['FWHM_mm']), float(r['dSUVR_pct'])) for r in rows if r['model'] == 'v3' and r['condition'] == cond and r['voxel'] == '1mm'
                 and r['ROI'] == 'CTX' and r['cT'] == '2.0' and r['cW'] == '2.0' and r['cX'] == '0.0')
    f_, d_ = zip(*pts); a.plot(f_, d_, marker=mk, ms=4, color='0.2', lw=0.9, label=cond)
a.set_xlabel('PSF FWHM (mm)'); a.set_ylabel('ΔSUVR relative to F0 (%)'); a.set_xticks([0, 3, 4, 5, 6, 8]); a.set_ylim(-14, 0)
a.axhline(0, color='0.6', lw=0.6); a.legend(frameon=False, loc='center right'); a.set_title('a  Gaussian blurring (c_T = c_W = 2.0)', loc='left', fontweight='bold')
a = ax[1]
r5 = {r['CL'] + '|' + r['protocol']: r for r in csv.DictReader(open(H + 'recon/recon_summary_5e7.csv'))}
r1 = {r['CL'] + '|' + r['protocol']: r for r in csv.DictReader(open(H + 'recon/recon_summary_1e7.csv'))}
labs = ['Blur 1 mm\nFWHM 6', 'Blur 2 mm\nFWHM 5', 'OSEM', 'OSEM +\nresolution\nmodelling']
for j, CL in enumerate((25, 100)):
    vals = [nat['../v3'][f'flutemetamol|6|2.0|{CL}']['slope'], float(r5[f'{CL}|blur_only']['slope_noisefree'])]
    xs = np.arange(4) + (j - 0.5) * 0.3
    a.scatter(xs[:2], vals, s=16, color=C[CL], marker='D', zorder=3)
    for k, p in enumerate(['OSEM_noPSF_4it12s_pf4', 'OSEM_PSF_8it12s']):
        m5, s5 = float(r5[f'{CL}|{p}']['slope_noisy_mean']), float(r5[f'{CL}|{p}']['slope_noisy_sd'])
        m1, s1 = float(r1[f'{CL}|{p}']['slope_noisy_mean']), float(r1[f'{CL}|{p}']['slope_noisy_sd'])
        a.errorbar(xs[2 + k] - 0.05, m5, yerr=s5, fmt='o', ms=4, color=C[CL], capsize=2, lw=0.8)
        a.errorbar(xs[2 + k] + 0.05, m1, yerr=s1, fmt='o', ms=4, mfc='white', color=C[CL], capsize=2, lw=0.8)
a.set_xticks(range(4)); a.set_xticklabels(labs, fontsize=6.8); a.set_ylabel('Slope (CL per 1% GM loss)'); a.set_ylim(-1.9, 0)
a.axhline(0, color='0.6', lw=0.6)
for CL in (25, 100): a.scatter([], [], s=14, color=C[CL], label=f'{CL} CL')
a.scatter([], [], marker='D', s=12, color='0.3', label='noise-free'); a.errorbar([], [], yerr=[], fmt='o', ms=4, color='0.3', label='5×10⁷ counts')
a.errorbar([], [], yerr=[], fmt='o', ms=4, mfc='white', color='0.3', label='1×10⁷ counts')
a.legend(frameon=False, loc='upper center', ncol=3, fontsize=6.5); a.set_ylim(-1.9, 0.55); a.set_yticks([-1.5, -1.0, -0.5, 0.0]); a.set_title('b  Noise and reconstruction', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(OUT + 'Figure3.png'); fig.savefig(OUT + 'Figure3.tif', pil_kwargs={'compression': 'tiff_lzw'}); plt.close(fig)

# ---------------- Figure 4
TR = [('PiB', '[¹¹C]PiB'), ('flutemetamol', '[¹⁸F]flutemetamol'), ('florbetaben', '[¹⁸F]florbetaben'), ('florbetapir', '[¹⁸F]florbetapir')]
fig, ax = plt.subplots(figsize=(120 * MM, 72 * MM))
for j, CL in enumerate((25, 100)):
    for i, (t, lab) in enumerate(TR):
        k = f'{t}|6|2.0|{CL}'; x0 = i + (j - 0.5) * 0.36
        vn = [nat[d][k]['slope'] for d in ANAT]; vs = [spm[d][k]['slope'] for d in SA]
        ax.scatter(x0 - 0.07 + np.linspace(-0.04, 0.04, 5), vn, s=8, color=C[CL], alpha=0.55, lw=0)
        ax.errorbar(x0 - 0.07, np.mean(vn), yerr=np.std(vn, ddof=1), fmt='o', ms=5, color=C[CL], capsize=2, lw=0.9)
        ax.errorbar(x0 + 0.07, np.mean(vs), yerr=np.std(vs, ddof=1), fmt='o', ms=5, mfc='white', color=C[CL], capsize=2, lw=0.9)
ax.set_xticks(range(4)); ax.set_xticklabels([l for _, l in TR]); ax.set_ylabel('Slope (CL per 1% GM loss)'); ax.set_ylim(-2.0, 0)
ax.axhline(0, color='0.6', lw=0.6)
for CL in (25, 100): ax.scatter([], [], s=16, color=C[CL], label=f'{CL} CL')
ax.errorbar([], [], yerr=[], fmt='o', ms=5, color='0.3', label='native, mean ± SD (dots: anatomies)')
ax.errorbar([], [], yerr=[], fmt='o', ms=5, mfc='white', color='0.3', label='SPM25 standard space, mean ± SD')
ax.legend(frameon=False, loc='lower left', fontsize=6.5)
fig.tight_layout(); fig.savefig(OUT + 'Figure4.png'); fig.savefig(OUT + 'Figure4.tif', pil_kwargs={'compression': 'tiff_lzw'}); plt.close(fig)
# values used, for the legend check
for CL in (0, 25, 100):
    x, y, _ = dcl_points('../v3', CL=CL); print('fig2a', CL, np.round(np.polyfit(x, y, 1)[0], 3))
print('done')
