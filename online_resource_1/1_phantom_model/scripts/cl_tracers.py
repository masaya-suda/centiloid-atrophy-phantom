"""Tracer-specific Centiloid-equivalent bias. Primary: [18F]flutemetamol (Battle 2018).
Secondary: PiB (Klunk 2015), florbetaben (Rowe 2017), florbetapir (Navitsky 2018 as quoted in PMC10338776).
For each tracer and target CL, cT is solved so that the baseline (F0) simulated SUVR equals the tracer's SUVR
for that CL; dCL = a * dSUVR. Equations apply to standard-pipeline SUVR (CTX / whole cerebellum)."""
import json,csv,numpy as np
R=json.load(open('pet_component_means.json'))
TR={'flutemetamol':(121.42,-121.16),'PiB':(100/1.067,-100*1.009/1.067),'florbetaben':(153.4,-154.9),'florbetapir':(175.2,-182.2)}
def m(c,f,roi,cT,cW,vox='1mm'):
  d=R[c][f'{f}|{vox}|{roi}'];return cT*d['cer']+d['cbl']+cW*d['wm']
def suvr(c,f,roi,cT,cW): return m(c,f,roi,cT,cW)/m(c,f,'WC',cT,cW)
def solve(target,f,cW,roi):
  lo,hi=0.0,20.0
  for _ in range(80):
    x=(lo+hi)/2
    if suvr('v3_F0',f,roi,x,cW)<target: lo=x
    else: hi=x
  return x
conds=['F1','F2','F3','F4','C10','C15','C20','F4_V50']
Q={n:json.load(open(f'model_v3/{n}/QC.json')) for n in ['F0']+conds}
loss={n:100*(1-Q[n]['CTX_fixed_GM_WM_CSF_ml'][0]/Q['F0']['CTX_fixed_GM_WM_CSF_ml'][0]) for n in conds}
rows=[]
for tr,(a,b) in TR.items():
  for f in [4,6,8]:
    for cW in [1.5,2.0,2.5]:
      for cl in [0,25,50,100]:
        for roi in ['CTX','CTX_GMmask','CTX_GMmask_F0']:
          s0t=(cl-b)/a;cT=solve(s0t,f,cW,roi);s0=suvr('v3_F0',f,roi,cT,cW)
          for n in conds:
            s=suvr('v3_'+n,f,roi,cT,cW)
            rows.append(dict(tracer=tr,a=round(a,4),b=round(b,4),FWHM=f,cW=cW,anchor_CL=cl,ROI=roi,cT=round(cT,4),SUVR0=round(s0,4),condition=n,CTX_GM_loss_pct=round(loss[n],3),SUVR=round(s,5),dSUVR_pct=round(100*(s/s0-1),3),dCL=round(a*(s-s0),3)))
with open('CL_by_tracer.csv','w') as fh:
  w=csv.DictWriter(fh,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def g(**k): return [r for r in rows if all(r[x]==y for x,y in k.items())]
slopes=[]
for tr in TR:
  for f in [4,6,8]:
    for cW in [1.5,2.0,2.5]:
      for cl in [0,25,50,100]:
        for roi in ['CTX','CTX_GMmask','CTX_GMmask_F0']:
          rr=[r for r in g(tracer=tr,FWHM=f,cW=cW,anchor_CL=cl,ROI=roi) if r['condition']!='F4_V50']
          x=[r['CTX_GM_loss_pct'] for r in rr];y=[r['dCL'] for r in rr]
          slopes.append(dict(tracer=tr,FWHM=f,cW=cW,anchor_CL=cl,ROI=roi,slope_dCL_per_pct=round(np.polyfit(x,y,1)[0],4),R2=round(np.corrcoef(x,y)[0,1]**2,5),cT=rr[0]['cT'],C20_dCL=[r['dCL'] for r in rr if r['condition']=='C20'][0],F4_dCL=[r['dCL'] for r in rr if r['condition']=='F4'][0]))
with open('CL_slope_by_tracer.csv','w') as fh:
  w=csv.DictWriter(fh,fieldnames=slopes[0]);w.writeheader();w.writerows(slopes)
print('tracer | CL | slope (cW1.5 / 2.0 / 2.5) | F4 dCL (cW2) | C20 dCL (cW2) | cT(cW2)   [FWHM6, fixed CTX]')
for tr in TR:
  for cl in [0,25,50,100]:
    s=[next(x for x in slopes if x['tracer']==tr and x['FWHM']==6 and x['cW']==c and x['anchor_CL']==cl and x['ROI']=='CTX') for c in [1.5,2.0,2.5]]
    print(f"{tr:12s} {cl:4d} | {s[0]['slope_dCL_per_pct']:7.3f} {s[1]['slope_dCL_per_pct']:7.3f} {s[2]['slope_dCL_per_pct']:7.3f} | {s[1]['F4_dCL']:7.2f} | {s[1]['C20_dCL']:7.2f} | cT {s[1]['cT']}")
print('\nFMM CL25 & CL100 slope by FWHM (cW2, CTX):',[(f,[next(x['slope_dCL_per_pct'] for x in slopes if x['tracer']=='flutemetamol' and x['FWHM']==f and x['cW']==2.0 and x['anchor_CL']==cl and x['ROI']=='CTX') for cl in (25,100)]) for f in (4,6,8)])
print('FMM C20 CL100 by ROI (cW2,F6):',[(roi,next(x['C20_dCL'] for x in slopes if x['tracer']=='flutemetamol' and x['FWHM']==6 and x['cW']==2.0 and x['anchor_CL']==100 and x['ROI']==roi)) for roi in ['CTX','CTX_GMmask','CTX_GMmask_F0']])
print('min R2',min(x['R2'] for x in slopes))
