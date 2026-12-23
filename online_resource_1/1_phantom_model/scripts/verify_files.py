import sys,json,numpy as np,glob
sys.path.insert(0,'.')
from nii import load
base={}
for f in glob.glob('model_v3/F0/material_GM/*.nii.gz'): base[f.split('/')[-1]]=load(f)[0].sum()/1000
for n in ['F1','F4','C20']:
  out={}
  for k,b in base.items(): out[k.replace('_GM_fraction.nii.gz','')[:12]]=round(100*(1-load(f'model_v3/{n}/material_GM/{k}')[0].sum()/1000/b),3)
  G,a,h=load(f'model_v3/{n}/GM_fraction.nii.gz');W=load(f'model_v3/{n}/WM_fraction.nii.gz')[0];C=load(f'model_v3/{n}/CSF_fraction.nii.gz')[0];L=load(f'model_v3/{n}/glial_fraction.nii.gz')[0]
  print(n,out,'header q/s',h['qform'],h['sform'],'aff ok',np.allclose(a,np.load('A.npy')),'GM+WM+gli+CSF max',float((G+W+C+L).max()))
