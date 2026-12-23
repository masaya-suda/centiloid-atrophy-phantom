import numpy as np,json
from scipy import ndimage as ndi
o=np.array([-90,-126,-72.])
names=['F0','F1','F2','F3','F4','C10','C15','C20','F4_V25','F4_V50']
T={n:np.load(f'model_v3/{n}/_T.npy') for n in names}
G={n:T[n][...,2] for n in names};C={n:T[n][...,1] for n in names};W={n:T[n][...,3]+T[n][...,8] for n in names}
X,Y,Z=np.meshgrid(*[np.arange(s)+o[i] for i,s in enumerate(G['F0'].shape)],indexing='ij')
WC=np.load('WC.npy');CTX=np.load('CTX.npy');vent=np.load('vent_mask.npy')
out={}
# voxelwise monotonicity along F0..F4
F=['F0','F1','F2','F3','F4']
out['F_voxelwise_GM_monotone_nonincreasing']=bool(all((G[F[i+1]]<=G[F[i]]+1e-7).all() for i in range(4)))
out['F_voxelwise_CSF_monotone_nondecreasing']=bool(all((C[F[i+1]]>=C[F[i]]-1e-7).all() for i in range(4)))
out['any_GM_or_WM_increase_vs_F0']={n:int(((G[n]>G['F0']+1e-7)|(W[n]>W['F0']+1e-7)).sum()) for n in names}
rows={}
for side,sx in [('R',1),('L',-1)]:
  box=(sx*X>=18)&(sx*X<=45)&(Y>=-45)&(Y<=5)&(Z>=-35)&(Z<=5)
  th=box&(C['F0']>0.5)
  rows[f'MTL_{side}_CSF_in_baseline_CSF_pockets_ml']=[round(float(C[n][th].sum())/1000,4) for n in names]
  rows[f'MTL_{side}_box_total_CSF_ml']=[round(float(C[n][box].sum())/1000,4) for n in names]
  hb=(sx*X>=22)&(sx*X<=42)&(Y>=-42)&(Y<=-2)&(Z>=-28)&(Z<=-2)
  rows[f'temporal_horn_box_{side}_CSF_ml']=[round(float(C[n][hb].sum())/1000,4) for n in names]
rows['ventricle_mask_CSF_ml']=[round(float(C[n][vent].sum())/1000,3) for n in names]
rows['WC_GM_WM_CSF_ml']=[[round(float((WC*a[n]).sum())/1000,4) for a in (G,W,C)] for n in names]
rows['CTX_fixed_GM_ml']=[round(float((CTX*G[n]).sum())/1000,3) for n in names]
rows['CTX_fixed_GM_change_pct']=[round(100*(float((CTX*G[n]).sum())/float((CTX*G['F0']).sum())-1),3) for n in names]
rows['CTX_GMweight_fraction_changed_gt_0.01']=[round(float((CTX*G['F0'])[abs(G[n]-G['F0'])>0.01].sum()/(CTX*G['F0']).sum()),4) for n in names]
boxes={'occipital_pole':(abs(X)<18)&(Y<-85)&(Z>-10)&(Z<20),'R_central':(X>25)&(X<55)&(Y>-30)&(Y<-5)&(Z>45)&(Z<70),'L_central':(X<-25)&(X>-55)&(Y>-30)&(Y<-5)&(Z>45)&(Z<70),
'R_insula':(X>30)&(X<42)&(Y>-15)&(Y<20)&(Z>-5)&(Z<15),'R_ant_striatum':(X>8)&(X<25)&(Y>5)&(Y<25)&(Z>-5)&(Z<15),'L_thalamus':(X>=-22)&(X<=-2)&(Y>=-40)&(Y<=-5)&(Z>=-5)&(Z<=18),'precuneus':(abs(X)<15)&(Y>-75)&(Y<-50)&(Z>25)&(Z<55)}
for k,b in boxes.items(): rows['GM_pct_change_box_'+k]=[round(100*(float(G[n][b].sum())/float(G['F0'][b].sum())-1),3) for n in names]
rows['total_GM_ml']=[round(float(G[n].sum())/1000,2) for n in names]
rows['total_WM_ml']=[round(float(W[n].sum())/1000,2) for n in names]
rows['total_CSF_ml']=[round(float(C[n].sum())/1000,2) for n in names]
out['conditions']=names;out['measures']=rows
json.dump(out,open('model_v3/morphology_QC_v3.json','w'),indent=1)
print(json.dumps(out,indent=0)[:6000])
