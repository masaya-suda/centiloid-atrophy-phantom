# Independent direct check (no linear-superposition shortcut), reading the written NIfTI files
import sys,numpy as np
from scipy import ndimage as ndi
sys.path.insert(0,'.')
from nii import load
WC=np.load('WC.npy');CTX=np.load('CTX.npy');cb=WC>0.01
def suvr(n,cT,cW,f):
  GM=load(f'model_v3/{n}/GM_fraction.nii.gz')[0];WM=load(f'model_v3/{n}/WM_fraction.nii.gz')[0];GL=load(f'model_v3/{n}/glial_fraction.nii.gz')[0]
  A=np.where(cb,1.0,cT)*GM+cW*(WM+GL)
  B=ndi.gaussian_filter(A,f/2.3548,mode='constant')
  return (B*CTX).sum()/CTX.sum()/((B*WC).sum()/WC.sum())
cT=4.2039;s0=suvr('F0',cT,2.0,6);s1=suvr('C20',cT,2.0,6)
print('SUVR F0',s0,'C20',s1,'dCL',100*(s1-s0)/1.067)
