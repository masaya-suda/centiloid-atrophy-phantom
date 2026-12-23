"""BrainWeb-20 fuzzy models (raw byte, 0.5 mm, 362x434x362 z,y,x) -> 1 mm 10-slot T0 on the v3 grid.
Slots (as v3): 0 bck, 1 csf(+vessels), 2 GM, 3 WM, 4 fat, 5 muscle, 6 muscle/skin, 7 skull(+marrow), 8 glia(=0), 9 connective(+dura)."""
import sys, gzip, numpy as np, json
sys.path.insert(0,'<WORK>/v3')
from nii import save
R='<INPUT>/Analysis/brainweb_extra/'
slot={'_bck':0,'_csf':1,'_ves':1,'_gry':2,'_wht':3,'_fat':4,'_mus':5,'_m-s':6,'_skl':7,'_mrw':7,'_fat2':9,'_dura':9}
A=np.diag([1.,1,1,1]); A[:3,3]=[-90,-126,-72]
for s in sys.argv[1:]:
    T=np.zeros((181,217,181,10),np.float32); info={}
    for t,k in slot.items():
        a=((np.frombuffer(gzip.open(f'{R}subject{s}/subject{s}{t}.rawb.gz').read(),np.int8).astype(np.float32)+128)/255).reshape(362,434,362).transpose(2,1,0).astype(np.float32)
        info[t]=round(float(a.max()),3)
        T[...,k]+=a.reshape(181,2,217,2,181,2).mean((1,3,5))
    tot=T.sum(-1); print(s,'raw sum range',float(tot.min()),float(tot.max()),'max per class',info)
    T/=np.maximum(tot,1e-6)[...,None]
    np.save(f'T0_{s}.npy',T)
    save(T[...,2],A,f'GM_{s}.nii.gz'); save(T[...,3],A,f'WM_{s}.nii.gz')
    print(s,'GM mL',round(float(T[...,2].sum())/1000,1),'WM mL',round(float(T[...,3].sum())/1000,1),'CSF mL',round(float(T[...,1].sum())/1000,1))
