"""Atlas-transfer QC figures (F0 of each anatomy): CTX contour, WC contour, 8 atrophy regions on the synthetic T1."""
import sys, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
H = '<WORK>/'
sys.path.insert(0, H + 'v3'); from nii import load
OUT = H + 'atlasqc/'
AN = {'ref': H + 'v3', 's04': H + 'anat/s04', 's05': H + 'anat/s05', 's06': H + 'anat/s06', 's18': H + 'anat/s18'}
O = np.array([-90, -126, -72])
REG = ['right_hippocampus', 'left_hippocampus', 'right_amygdala', 'left_amygdala', 'entorhinal',
       'temporal_association', 'posterior_association', 'frontal_association']
RCOL = ['#e6194b', '#f58231', '#ffe119', '#bfef45', '#3cb44b', '#42d4f4', '#4363d8', '#f032e6']
ix = lambda mm, ax: int(round(mm - O[ax]))
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9})

def sl(v, ax, mm):
    i = ix(mm, ax)
    s = v[i] if ax == 0 else (v[:, i] if ax == 1 else v[:, :, i])
    return np.rot90(s)

def show(a, img, title):
    a.imshow(img, cmap='gray', vmin=0, vmax=1100, interpolation='nearest'); a.set_title(title); a.axis('off')

metrics = {}
for an, d in AN.items():
    mri = load(f'{d}/model_v3/F0/MRI_T1_SPGR_approx.nii.gz')[0]
    GM = load(f'{d}/model_v3/F0/GM_fraction.nii.gz')[0]; WM = load(f'{d}/model_v3/F0/WM_fraction.nii.gz')[0]
    CSF = load(f'{d}/model_v3/F0/CSF_fraction.nii.gz')[0]
    CTX = np.load(f'{d}/CTX.npy'); WC = np.load(f'{d}/WC.npy'); M = np.load(f'{d}/material_G0.npz')
    # --- metrics
    def comp(w):
        t = (w * (GM + WM + CSF)).sum(); other = w.sum() - t
        return dict(GM=round(float((w * GM).sum() / w.sum()), 3), WM=round(float((w * WM).sum() / w.sum()), 3),
                    CSF=round(float((w * CSF).sum() / w.sum()), 3), outside=round(float(other / w.sum()), 3), mL=round(float(w.sum() / 1000), 1))
    metrics[an] = dict(CTX=comp(CTX), WC=comp(WC), regions_GM_mL={k: round(float(M[k].sum() / 1000), 2) for k in REG})
    # --- figure 1: CTX
    f, ax = plt.subplots(2, 4, figsize=(12, 6.6), facecolor='white')
    for a, (axn, mm, t) in zip(ax.ravel(), [(2, -10, 'axial z=-10'), (2, 10, 'axial z=+10'), (2, 30, 'axial z=+30'), (2, 50, 'axial z=+50'),
                                            (1, 20, 'coronal y=+20'), (1, -20, 'coronal y=-20'), (1, -60, 'coronal y=-60'), (0, 30, 'sagittal x=+30')]):
        show(a, sl(mri, axn, mm), t); a.contour(sl(CTX, axn, mm) > 0.5, levels=[0.5], colors='#ff3b30', linewidths=1.4)
    f.suptitle(f'{an}: standard cortical VOI (CTX, red) on the synthetic T1 (F0)', fontsize=10); f.tight_layout()
    f.savefig(f'{OUT}{an}_ctx.png', dpi=96); plt.close(f)
    # --- figure 2: WC
    f, ax = plt.subplots(1, 4, figsize=(12, 3.6), facecolor='white')
    for a, (axn, mm, t) in zip(ax, [(2, -45, 'axial z=-45'), (2, -30, 'axial z=-30'), (1, -60, 'coronal y=-60'), (0, 12, 'sagittal x=+12')]):
        show(a, sl(mri, axn, mm), t); a.contour(sl(WC, axn, mm) > 0.5, levels=[0.5], colors='#00c7ff', linewidths=1.6)
    f.suptitle(f'{an}: whole-cerebellum reference VOI (WC, cyan)', fontsize=10); f.tight_layout()
    f.savefig(f'{OUT}{an}_wc.png', dpi=96); plt.close(f)
    # --- figure 3: regions
    lab = np.zeros(GM.shape, np.int16); best = np.zeros(GM.shape, np.float32)
    for i, k in enumerate(REG):
        m = M[k]; sel = m > np.maximum(best, 0.05); lab[sel] = i + 1; best[sel] = m[sel]
    cmap = ListedColormap(['none'] + RCOL)
    f, ax = plt.subplots(1, 4, figsize=(12, 3.6), facecolor='white')
    for a, (axn, mm, t) in zip(ax, [(1, -10, 'coronal y=-10'), (1, -25, 'coronal y=-25'), (2, -18, 'axial z=-18'), (0, -28, 'sagittal x=-28')]):
        show(a, sl(mri, axn, mm), t); L = sl(lab, axn, mm).astype(float); L[L == 0] = np.nan
        a.imshow(L, cmap=ListedColormap(RCOL), vmin=0.5, vmax=8.5, alpha=0.55, interpolation='nearest')
    f.suptitle(f'{an}: atrophy target regions (Neuromorphometrics labels)', fontsize=10); f.tight_layout()
    f.savefig(f'{OUT}{an}_regions.png', dpi=96); plt.close(f)
    print(an, metrics[an], flush=True)
json.dump(metrics, open(OUT + 'atlas_qc_metrics.json', 'w'), indent=1)
