import sys,numpy as np
sys.path.insert(0,'.')
from nii import load,save
from scipy import ndimage as ndi
M='<WORK>/m/'
raw,A,_=load(M+'reference/BrainWeb_original_10class_fraction.nii.gz')
T=raw/raw.sum(-1,keepdims=True)
np.save('T0.npy',T.astype(np.float32));np.save('A.npy',A)
regs=['right_hippocampus','left_hippocampus','right_amygdala','left_amygdala','entorhinal','temporal_association','posterior_association','frontal_association']
mats={}
for r in regs:
  m,_,_=load(M+f'model/grade_0/material_GM/{r}_GM_fraction.nii.gz');mats[r]=m
np.savez_compressed('material_G0.npz',**mats)
ctx,_,_=load(M+'model/grade_0/PET_VOI_weights/CTX_fixed_Grade0_native_ROI.nii.gz')
wc,_,_=load(M+'model/grade_0/PET_VOI_weights/WC_fixed_Grade0_native_ROI.nii.gz')
np.save('CTX.npy',ctx);np.save('WC.npy',wc)
GM=T[...,2]
for r in regs:
  m=mats[r];sup=m>1e-6;ratio=m[sup]/np.maximum(GM[sup],1e-9)
  print(r,'mL',m.sum()/1000,'support vox',sup.sum(),'ratio min/med/max',ratio.min(),np.median(ratio),ratio.max())
# test self-save/load
save(ctx,A,'test.nii.gz');c2,a2,h=load('test.nii.gz');print('roundtrip',np.abs(c2-ctx).max(),np.allclose(a2,A),h['qform'],h['sform'])
