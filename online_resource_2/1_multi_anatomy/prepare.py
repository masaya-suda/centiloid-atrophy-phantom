"""Inputs for gen_v3.py in anatomy s: atlas supports and CTX/WC weights pulled from the reference
(BrainWeb Colin, v3 F0) through ANTs ref->subject transforms; ventricle mask by the v3 rule."""
import sys, os, subprocess, numpy as np
from scipy import ndimage as ndi
H='<WORK>/'
sys.path.insert(0,H+'v3'); from nii import save, load
A_=H+'ants_dl/ants/ants-2.5.4/bin/'
s=sys.argv[1]; D=H+f'anat/s{s}'; os.makedirs(D,exist_ok=True)
T=np.load(H+f'anat/T0_{s}.npy'); A=np.load(H+'v3/A.npy')
ref=dict(np.load(H+'v3/material_G0.npz'))
def warp(arr, interp='Linear'):
    save(arr.astype(np.float32),A,D+'/_in.nii.gz')
    subprocess.run(f'{A_}antsApplyTransforms -d 3 -i {D}/_in.nii.gz -r {H}anat/GM_{s}.nii.gz -o {D}/_out.nii.gz -n {interp} -t {H}anat/ref2s{s}_1Warp.nii.gz -t {H}anat/ref2s{s}_0GenericAffine.mat',shell=True,check=True)
    return np.squeeze(load(D+'/_out.nii.gz')[0])
G=T[...,2]; mats={}
for k,v in ref.items():
    sup=warp((v>1e-6).astype(np.float32))>0.5
    mats[k]=(G*sup).astype(np.float32)
np.savez_compressed(D+'/material_G0.npz',**mats)
for n in ['CTX','WC']: np.save(D+f'/{n}.npy',np.clip(warp(np.load(H+f'v3/{n}.npy')),0,1).astype(np.float32))
np.save(D+'/T0.npy',T); np.save(D+'/A.npy',A)
C,Gm,W=T[...,1],T[...,2],T[...,3]+T[...,8]; k=lambda a: ndi.uniform_filter(a,7)
ratio=k(W)/(k(W)+k(Gm)+1e-6); ic=(C+Gm+T[...,3]+T[...,8])>0.5
d=ndi.distance_transform_edt(ndi.binary_fill_holes(ndi.binary_closing(ic,iterations=5)))
seed=(C>=0.6)&(ratio>0.55)&(d>=10); l,n=ndi.label(seed); sz=ndi.sum(seed,l,range(1,n+1))
v=np.isin(l,1+np.flatnonzero(sz>=30)); allow=(C>=0.4)&(d>=6)
for _ in range(6): v=(ndi.binary_dilation(v)&allow)|v
np.save(D+'/vent_mask.npy',v); np.save(D+'/mri_signals.npy',np.load(H+'v3/mri_signals.npy'))
for f in ['_in.nii.gz','_out.nii.gz']: os.remove(D+'/'+f)
print(s,'regions mL',{k:round(float(x.sum())/1000,1) for k,x in mats.items()},'ref',{k:round(float(x.sum())/1000,1) for k,x in ref.items()},'vent mL',v.sum()/1000,'CTX sum',float(np.load(D+'/CTX.npy').sum()/1000),'WC',float(np.load(D+'/WC.npy').sum()/1000))
