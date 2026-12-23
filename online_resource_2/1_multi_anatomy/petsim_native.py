"""Native fixed-VOI simulated PET for one anatomy directory (after gen_v3). FWHM 4/6/8 mm, 1-mm voxels."""
import sys, json, numpy as np
from scipy import ndimage as ndi
D=sys.argv[1]; CTX=np.load(D+'/CTX.npy'); WC=np.load(D+'/WC.npy'); cb=WC>0.01
conds=['F0','F1','F2','F3','F4','C10','C15','C20','F4_V25','F4_V50']; res={}
for n in conds:
    T=np.load(f'{D}/model_v3/{n}/_T.npy'); GM=T[...,2]
    comps=dict(cer=GM*~cb,cbl=GM*cb,wm=T[...,3]+T[...,8]); r={}
    for f in [4,6,8]:
        for k,v in comps.items():
            b=ndi.gaussian_filter(v,f/2.3548,mode='constant')
            r[f'{f}|{k}|CTX']=float((b*CTX).sum()/CTX.sum()); r[f'{f}|{k}|WC']=float((b*WC).sum()/WC.sum())
    q=json.load(open(f'{D}/model_v3/{n}/QC.json')); r['CTX_GM_ml']=q['CTX_fixed_GM_WM_CSF_ml'][0]
    res[n]=r; print(n,flush=True)
json.dump(res,open(D+'/native_components.json','w'))
