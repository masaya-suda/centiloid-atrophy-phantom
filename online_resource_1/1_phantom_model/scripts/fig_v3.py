import numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
o=np.array([-90,-126,-72.]);sig=np.load('mri_signals.npy')
names=['F0','F1','F2','F3','F4','C20','F4_V50']
T={n:np.load(f'model_v3/{n}/_T.npy') for n in names}
MR={n:np.einsum('...k,k->...',T[n],sig) for n in names}
def sl(v,p,c):
  if p=='cor': return v[:,int(c-o[1]),:].T,[o[0],o[0]+180,o[2],o[2]+180]
  if p=='axi': return v[:,:,int(c-o[2])].T,[o[0],o[0]+180,o[1],o[1]+216]
  return v[int(c-o[0]),:,:].T,[o[1],o[1]+216,o[2],o[2]+180]
def panel(vols,labels,planes,fn,cmap='gray',vmin=0,vmax=1700,title=''):
  fig,ax=plt.subplots(len(planes),len(vols),figsize=(2.5*len(vols),2.5*len(planes)),squeeze=False)
  for r,(p,c,zm) in enumerate(planes):
    for k,v in enumerate(vols):
      s,e=sl(v,p,c);a=ax[r,k];a.imshow(s,cmap=cmap,vmin=vmin,vmax=vmax,origin='lower',extent=e,interpolation='nearest')
      if zm:a.set_xlim(zm[0]);a.set_ylim(zm[1])
      a.set_xticks([]);a.set_yticks([])
      if r==0:a.set_title(labels[k],fontsize=9)
      if k==0:a.set_ylabel(f'{p} {"xyz"[["sag","cor","axi"].index(p)]}={c}',fontsize=8)
  fig.suptitle(title+f' | same world coords, window {vmin}..{vmax}, L on left',fontsize=9);fig.tight_layout();fig.savefig(fn,dpi=105);plt.close(fig)
whole=[('cor',-20,None),('cor',-4,None),('axi',-18,None),('sag',26,None),('sag',6,None),('axi',45,None)]
mtl=[('cor',-22,((-50,50),(-45,10))),('cor',-6,((-50,50),(-50,5))),('sag',26,((-50,10),(-45,5))),('sag',-26,((-50,10),(-45,5))),('axi',-20,((-50,50),(-50,20))),('axi',-28,((-50,50),(-40,25)))]
panel([MR[n] for n in names],names,whole,'fig/v3_A_MRI_whole.png',title='v3 synthetic SPGR MRI')
panel([MR[n] for n in names],names,mtl,'fig/v3_B_MRI_MTL.png',title='v3 MTL MRI')
panel([T[n][...,1] for n in names],names,mtl,'fig/v3_C_CSF_MTL.png',vmin=0,vmax=1,title='v3 CSF fraction MTL')
dn=['F1','F2','F3','F4','C20','F4_V50']
panel([T[n][...,2]-T['F0'][...,2] for n in dn],['dGM '+n for n in dn],whole,'fig/v3_D_dGM_whole.png',cmap='bwr',vmin=-0.5,vmax=0.5,title='v3 GM difference vs F0 (red=increase; none expected)')
panel([T[n][...,1]-T['F0'][...,1] for n in dn],['dCSF '+n for n in dn],mtl,'fig/v3_E_dCSF_MTL.png',cmap='bwr',vmin=-0.5,vmax=0.5,title='v3 CSF difference MTL (red=increase)')
panel([T[n][...,1]-T['F0'][...,1] for n in dn],['dCSF '+n for n in dn],whole,'fig/v3_F_dCSF_whole.png',cmap='bwr',vmin=-0.5,vmax=0.5,title='v3 CSF difference whole brain')
print('ok')
