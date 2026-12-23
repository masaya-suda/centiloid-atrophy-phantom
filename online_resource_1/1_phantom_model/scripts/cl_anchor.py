import json,numpy as np,csv
R=json.load(open('pet_component_means.json'))
def m(cond,f,vox,roi,cT,cW):
  d=R[cond][f'{f}|{vox}|{roi}'];return cT*d['cer']+d['cbl']+cW*d['wm']
def suvr(cond,f,vox,roi,cT,cW): return m(cond,f,vox,roi,cT,cW)/m(cond,f,vox,'WC',cT,cW)
def solve_cT(target,f,cW,vox='1mm',roi='CTX',base='v3_F0'):
  lo,hi=0.0,10.0
  for _ in range(80):
    c=(lo+hi)/2
    if suvr(base,f,vox,roi,c,cW)<target: lo=c
    else: hi=c
  return c
CL=lambda s:100*(s-1.009)/1.067
anch=[0,25,50,100,150];conds=['F1','F2','F3','F4','C10','C15','C20','F4_V50']
Q={n:json.load(open(f'model_v3/{n}/QC.json')) for n in ['F0']+conds}
loss={n:100*(1-Q[n]['CTX_fixed_GM_WM_CSF_ml'][0]/Q['F0']['CTX_fixed_GM_WM_CSF_ml'][0]) for n in conds}
rows=[]
for f in [4,6,8]:
  for cW in [1.5,2.0,2.5]:
    for a in anch:
      s0=1.009+a*1.067/100;cT=solve_cT(s0,f,cW)
      for roi in ['CTX','CTX_GMmask']:
        b=suvr('v3_F0',f,'1mm',roi,cT,cW)
        for n in conds:
          s=suvr('v3_'+n,f,'1mm',roi,cT,cW)
          rows.append(dict(FWHM=f,cW=cW,anchor_CL=a,cT_solved=round(cT,4),ROI=roi,condition=n,CTX_GM_loss_pct=round(loss[n],2),SUVR0=round(b,4),SUVR=round(s,4),dCL=round(CL(s)-CL(b),2)))
with open('CL_anchored_results.csv','w') as fh:
  w=csv.DictWriter(fh,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def g(f,cW,a,n,roi='CTX'): return next(r for r in rows if r['FWHM']==f and r['cW']==cW and r['anchor_CL']==a and r['condition']==n and r['ROI']==roi)
print('cT solved (FWHM6): ',{cW:[g(6,cW,a,'F1')['cT_solved'] for a in anch] for cW in [1.5,2.0,2.5]})
for cW in [1.5,2.0,2.5]:
  print(f'\nFWHM6 cW={cW} dCL (fixed CTX) rows=anchor CL, cols={conds}')
  for a in anch: print(a,[g(6,cW,a,n)['dCL'] for n in conds])
print('\nC20 dCL at CL100 by FWHM 4/6/8 (cW2):',[g(f,2.0,100,'C20')['dCL'] for f in [4,6,8]])
print('C20 dCL at CL100 GM-mask ROI (cW2,F6):',g(6,2.0,100,'C20','CTX_GMmask')['dCL'], ' F4:',g(6,2.0,100,'F4','CTX_GMmask')['dCL'])
# slope dCL per 1% CTX GM loss
for cW in [1.5,2.0,2.5]:
  for a in [0,25,100]:
    xs=[loss[n] for n in conds[:-1]];ys=[g(6,cW,a,n)['dCL'] for n in conds[:-1]]
    print('slope cW',cW,'CL',a,round(np.polyfit(xs,ys,1)[0],3),'CL per 1% CTX GM loss')
