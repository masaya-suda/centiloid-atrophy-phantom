"""Noise + OSEM reconstruction sensitivity analysis (baseline anatomy, [18F]flutemetamol, c_W = 2).
2-mm grid, 2D parallel-beam projector per axial slice, 3D Gaussian system PSF (FWHM 5 mm),
Poisson noise, OSEM without (post-filter 4 mm) and with resolution modelling (no post-filter)."""
import sys, json, numpy as np, scipy.sparse as sp, time
from scipy import ndimage as ndi
D='<WORK>/v3'
OUT='<WORK>/recon'
CONDS=['F0','F2','F4','C10','C15','C20']
CT={25:1.421,100:3.289}; CW=2.0; A_FMM=121.42
SYS_FWHM=5.0; VOX=2.0; NANG=132; NSUB=12; NB=128; N=128
COUNTS=float(sys.argv[1]) if len(sys.argv)>1 else 5e7
NREAL=int(sys.argv[2]) if len(sys.argv)>2 else 5

def down(a):  # 1-mm (181,217,181) -> 2-mm block mean, padded into 128x128 in-plane
    a=np.pad(a,((0,1),(0,1),(0,1)))
    b=a.reshape(91,2,109,2,91,2).mean((1,3,5))
    o=np.zeros((N,N,91),np.float32); o[18:18+91,9:9+109,:]=b; return o

# --- projector: pixel-driven, linear interpolation between bins
xs=(np.arange(N)-N/2+0.5); X,Y=np.meshgrid(xs,xs,indexing='ij'); X=X.ravel(); Y=Y.ravel()
th=np.arange(NANG)*np.pi/NANG; rows=[];cols=[];vals=[]
for i,t in enumerate(th):
    s=X*np.cos(t)+Y*np.sin(t)+NB/2-0.5; b0=np.floor(s).astype(int); w=s-b0
    for bb,ww in ((b0,1-w),(b0+1,w)):
        ok=(bb>=0)&(bb<NB); rows.append(i*NB+bb[ok]); cols.append(np.nonzero(ok)[0]); vals.append(ww[ok])
Afull=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(NANG*NB,N*N),dtype=np.float32)
subs=[np.concatenate([np.arange(a*NB,(a+1)*NB) for a in range(k,NANG,NSUB)]) for k in range(NSUB)]
Asub=[Afull[r] for r in subs]; AsubT=[a.T.tocsr() for a in Asub]
sens_sub=[np.asarray(at.sum(1)).ravel() for at in AsubT]
sig=SYS_FWHM/2.3548/VOX
G=lambda v: ndi.gaussian_filter(v,sig,mode='constant')
fwd=lambda v: Afull@v.reshape(N*N,-1)            # v (N,N,Z)

def osem(y,niter,psf):
    Z=y.shape[1]; x=np.ones((N,N,Z),np.float32)
    for it in range(niter):
        for k in range(NSUB):
            xp=G(x) if psf else x
            q=Asub[k]@xp.reshape(N*N,Z); r=y[subs[k]]/np.maximum(q,1e-9)
            bp=(AsubT[k]@r).reshape(N,N,Z); s=np.broadcast_to(sens_sub[k].reshape(N,N,1),bp.shape)
            if psf: bp=G(bp); s=G(np.ascontiguousarray(s))
            x=x*bp/np.maximum(s,1e-9)
    return x

CTX=down(np.load(D+'/CTX.npy')); WC=down(np.load(D+'/WC.npy'))
protocols={'OSEM_noPSF_4it12s_pf4':dict(niter=4,psf=False,pf=4.0),'OSEM_PSF_8it12s':dict(niter=8,psf=True,pf=0.0)}
res={}; loss={}; rng=np.random.default_rng(20261105)
cbmask=np.load(D+'/WC.npy')>0.01
for n in CONDS:
    T=np.load(f'{D}/model_v3/{n}/_T.npy',mmap_mode='r')
    GM=np.asarray(T[...,2]); WM=np.asarray(T[...,3])+np.asarray(T[...,8])
    loss[n]=float((GM*np.load(D+'/CTX.npy')).sum())
    gc=down(GM*~cbmask); gb=down(GM*cbmask); wm=down(WM); del GM,WM
    for CL,cT in CT.items():
        act=cT*gc+gb+CW*wm
        ybar=fwd(G(act)); scale=COUNTS/ybar.sum(); ybar=ybar*scale
        for pn,p in protocols.items():
            out=[]
            for r in range(NREAL+1):
                y=ybar if r==0 else rng.poisson(ybar).astype(np.float32)
                x=osem(y,p['niter'],p['psf'])
                if p['pf']>0: x=ndi.gaussian_filter(x,p['pf']/2.3548/VOX,mode='constant')
                out.append(float((x*CTX).sum()/CTX.sum()/((x*WC).sum()/WC.sum())))
            res[f'{n}|{CL}|{pn}']=out; print(n,CL,pn,round(out[0],4),round(float(np.std(out[1:])),4),time.strftime('%T'),flush=True)
        # reference: noise-free, no reconstruction (blur only)
        b=G(act); res[f'{n}|{CL}|blur_only']=[float((b*CTX).sum()/CTX.sum()/((b*WC).sum()/WC.sum()))]
F0=loss['F0']; lossp={n:100*(1-loss[n]/F0) for n in CONDS}
json.dump(dict(res=res,loss=lossp,counts=COUNTS,nreal=NREAL),open(f'{OUT}/recon_results_{COUNTS:.0e}.json','w'))
print('loss',lossp)
