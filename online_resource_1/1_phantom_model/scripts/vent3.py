import numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from scipy import ndimage as ndi
T=np.load('T0.npy');o=np.array([-90,-126,-72.])
C=T[...,1];G=T[...,2];W=T[...,3]+T[...,8]
k=lambda a:ndi.uniform_filter(a,7)
ratio=k(W)/(k(W)+k(G)+1e-6)
ic=(T[...,1]+T[...,2]+T[...,3]+T[...,8])>0.5
hull=ndi.binary_fill_holes(ndi.binary_closing(ic,iterations=5));d=ndi.distance_transform_edt(hull)
seed=(C>=0.6)&(ratio>0.55)&(d>=10)
lab,n=ndi.label(seed);sz=ndi.sum(seed,lab,range(1,n+1));seed=np.isin(lab,1+np.where(sz>=30)[0])
v=seed.copy()
allow=(C>=0.4)&(d>=6)
for i in range(6): v=ndi.binary_dilation(v)&allow|v
lab,n=ndi.label(v);sz=ndi.sum(v,lab,range(1,n+1))
print('vent mL',v.sum()/1000,'csf content mL',C[v].sum()/1000,'ncomp',n,sorted(sz.astype(int))[-6:])
for i in np.argsort(sz)[::-1][:6]: print(int(sz[i]),np.round(np.array(ndi.center_of_mass(v,lab,i+1))+o))
np.save('vent_mask.npy',v)
fig,ax=plt.subplots(2,4,figsize=(16,8))
for a,(p,c) in zip(ax.ravel(),[('z',-20),('z',-5),('z',8),('z',20),('y',-20),('y',-5),('y',-40),('x',26)]):
  if p=='z': s=lambda a_: a_[:,:,int(c-o[2])].T
  if p=='y': s=lambda a_: a_[:,int(c-o[1]),:].T
  if p=='x': s=lambda a_: a_[int(c-o[0]),:,:].T
  a.imshow(s(C),cmap='gray',origin='lower');a.contour(s(v.astype(float)),[0.5],colors='r',linewidths=0.6);a.set_title(f'{p}={c}');a.axis('off')
fig.savefig('vent_check.png',dpi=80)
