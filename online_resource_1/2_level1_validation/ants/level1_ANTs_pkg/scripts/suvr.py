import sys, os, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/..')
from nii import load
U='<INPUT>/masks/standard_centiloid/'
CTX=load(U+'voi_ctx_2mm.nii')[0]>0.5; WC=load(U+'voi_WhlCbl_2mm.nii')[0]>0.5
TPL=load('<INPUT>/spm/canonical/avg152T1.nii')[0]
def ncc(a,b,m): a=a[m]-a[m].mean(); b=b[m]-b[m].mean(); return float((a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum()))
def suvr(d):
    p=np.squeeze(load(d+'/pet_mni.nii.gz')[0]); m=np.squeeze(load(d+'/mr_mni.nii.gz')[0])
    return p[CTX].mean()/p[WC].mean(), ncc(m,TPL,TPL>0.2*TPL.max())
if __name__=='__main__':
    print(suvr(sys.argv[1]))
