import json,numpy as np,csv
R=json.load(open('pet_component_means.json'))
Q={n:json.load(open(f'model_v3/{n}/QC.json')) for n in ['F0','F1','F2','F3','F4','C10','C15','C20','F4_V25','F4_V50']}
ctx0=Q['F0']['CTX_fixed_GM_WM_CSF_ml'][0]
ctxloss={('v3_'+n):100*(1-q['CTX_fixed_GM_WM_CSF_ml'][0]/ctx0) for n,q in Q.items()}
v2ctx=[0,0.557,1.399,2.394,3.474]
for g in range(5): ctxloss[f'v2_G{g}']=v2ctx[g]
FW=[0,3,4,5,6,8];VOX=['1mm','2mm_p0','2mm_p1'];ROIS=['CTX','CTX_GMmask','CTX_GMmask_F0']
CT=[1.0,1.5,2.0,2.5];CW=[1.5,2.0,2.5];CX=[0.0,0.3]
def suvr(cond,f,vox,roi,cT,cW,cX=0.0):
  def m(r): d=R[cond][f'{f}|{vox}|{r}'];return cT*d['cer']+d['cbl']+cW*d['wm']+cX*d['ext']
  return m(roi)/m('WC')
rows=[]
for cond in R:
  base='v3_F0' if cond.startswith('v3') else 'v2_G0'
  for f in FW:
    for vox in VOX:
      for roi in ROIS:
        for cT in CT:
          for cW in CW:
            for cX in CX:
              if cX and not (vox=='1mm' and roi=='CTX'): continue
              s=suvr(cond,f,vox,roi,cT,cW,cX);s0=suvr(base,f,vox,roi,cT,cW,cX)
              si=suvr(cond,0,vox,roi,cT,cW,cX);si0=suvr(base,0,vox,roi,cT,cW,cX)
              rows.append(dict(model=cond[:2],condition=cond[3:],CTX_GM_loss_pct=round(ctxloss[cond],3),FWHM_mm=f,voxel=vox,ROI=roi,cT=cT,cW=cW,cX=cX,
                SUVR=round(s,5),SUVR_baseline=round(s0,5),dSUVR=round(s-s0,5),dSUVR_pct=round(100*(s/s0-1),4),
                dCL_PiB_equiv=round(100*(s-s0)/1.067,3),TFE_part=round(si-si0,5),resolution_part=round((s-si)-(s0-si0),5)))
with open('pet_results_long.csv','w') as fh:
  w=csv.DictWriter(fh,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(len(rows),'rows')
def get(model,cond,f=6,vox='1mm',roi='CTX',cT=2.0,cW=2.0,cX=0.0):
  return next(r for r in rows if r['model']==model and r['condition']==cond and r['FWHM_mm']==f and r['voxel']==vox and r['ROI']==roi and r['cT']==cT and r['cW']==cW and r['cX']==cX)
print('\n== v3, FWHM 6, 1mm, fixed CTX, cT=2.0,cW=2.0: condition / CTXloss / dSUVR% / dCL / TFE / res')
for c in ['F1','F2','F3','F4','C10','C15','C20','F4_V25','F4_V50']:
  r=get('v3',c);print(c,r['CTX_GM_loss_pct'],r['dSUVR_pct'],r['dCL_PiB_equiv'],r['TFE_part'],r['resolution_part'])
print('\n== F4 & C20 dSUVR% by FWHM (cT=2,cW=2, fixed CTX, 1mm)')
for c in ['F4','C20']: print(c,[get('v3',c,f=f)['dSUVR_pct'] for f in FW])
print('\n== C20 dSUVR% by cT x cW (FWHM6)')
for cT in CT: print(cT,[get('v3','C20',cT=cT,cW=cW)['dSUVR_pct'] for cW in CW])
print('\n== C20 by ROI (FWHM6,cT2,cW2)',[ (roi,get('v3','C20',roi=roi)['dSUVR_pct']) for roi in ROIS])
print('== F4 by ROI',[ (roi,get('v3','F4',roi=roi)['dSUVR_pct']) for roi in ROIS])
print('\n== voxel effect C20 FWHM6',[ (v,get('v3','C20',vox=v)['dSUVR_pct']) for v in VOX])
print('== baseline SUVR abs F0 by FWHM (cT2,cW2)',[get('v3','F0',f=f)['SUVR'] for f in FW])
print('== baseline SUVR abs by voxel at FWHM6',[get('v3','F0',vox=v)['SUVR'] for v in VOX])
print('\n== v2 vs v3 (FWHM6,cT2,cW2) dSUVR% by grade');print('v2',[get('v2',f'G{g}')['dSUVR_pct'] for g in range(1,5)]);print('v3',[get('v3',f'F{g}')['dSUVR_pct'] for g in range(1,5)])
print('\n== extracranial 0.3 F4,C20 (FWHM6)',[get('v3',c,cX=0.3)['dSUVR_pct'] for c in ['F4','C20']],'vs',[get('v3',c)['dSUVR_pct'] for c in ['F4','C20']])
# slope dSUVR% per % CTX GM loss across v3 F and C
import numpy as np
for cT in CT:
  for cW in [1.5,2.5]:
    xs=[get('v3',c,cT=cT,cW=cW)['CTX_GM_loss_pct'] for c in ['F1','F2','F3','F4','C10','C15','C20']];ys=[get('v3',c,cT=cT,cW=cW)['dSUVR_pct'] for c in ['F1','F2','F3','F4','C10','C15','C20']]
    b=np.polyfit(xs,ys,1);print('slope cT',cT,'cW',cW,'dSUVR% per 1% CTX GM loss',round(b[0],4),'intercept',round(b[1],4),'R2',round(np.corrcoef(xs,ys)[0,1]**2,4))
