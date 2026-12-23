import numpy as np
T=np.load('T0.npy');MRI=np.load('../work/MRI0.npy')
m=T.sum(-1)>0.5
idx=np.random.default_rng(0).choice(np.flatnonzero(m.ravel()),400000,replace=False)
X=T.reshape(-1,10)[idx];y=MRI.ravel()[idx]
s,res,rk,_=np.linalg.lstsq(X,y,rcond=None)
pred=T.reshape(-1,10)@s
print('signals',np.round(s,4).tolist(),'max abs err',np.abs(pred-MRI.ravel()).max())
np.save('mri_signals.npy',s)
