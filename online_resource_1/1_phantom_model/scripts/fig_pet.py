import csv,json,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e'})
C=['#2a78d6','#eb6834','#1baf7a']
rows=list(csv.DictReader(open('CL_anchored_results.csv')))
def sel(**k): return [r for r in rows if all(str(r[a])==str(b) for a,b in k.items())]
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
a=ax[0]
for i,cl in enumerate([0,25,100]):
  rr=[r for r in sel(FWHM=6,cW=2.0,anchor_CL=cl,ROI='CTX') if r['condition']!='F4_V50']
  x=[float(r['CTX_GM_loss_pct']) for r in rr];y=[float(r['dCL']) for r in rr]
  o=np.argsort(x);x=np.array(x)[o];y=np.array(y)[o]
  a.plot(x,y,'-',color=C[i],lw=2);a.plot(x,y,'o',color=C[i],ms=6,mec='#fcfcfb',mew=1.5)
  a.text(x[-1]+0.4,y[-1],f'CL {cl}',color='#0b0b0b',va='center',fontsize=9)
a.axhline(0,color='#bdbcb5',lw=0.8);a.set_xlim(0,23.5)
a.set_xlabel('CTX VOI内のGM減少 (%)  [F1–F4, C10–C20]');a.set_ylabel('ΔCL（PiB換算、Grade0基準）')
a.set_title('萎縮によるCL換算バイアス\nFWHM 6 mm・WM/小脳GM=2.0・固定VOI',fontsize=10,loc='left')
a=ax[1]
fw=[0,3,4,5,6,8]
data=list(csv.DictReader(open('pet_results_long.csv')))
for i,c in enumerate(['F4','C20']):
  y=[float(next(r['dSUVR_pct'] for r in data if r['model']=='v3' and r['condition']==c and r['FWHM_mm']==str(f) and r['voxel']=='1mm' and r['ROI']=='CTX' and r['cT']=='2.0' and r['cW']=='2.0' and r['cX']=='0.0')) for f in fw]
  a.plot(fw,y,'-',color=C[i],lw=2);a.plot(fw,y,'o',color=C[i],ms=6,mec='#fcfcfb',mew=1.5);a.text(8.3,y[-1],c,va='center',fontsize=9)
a.set_xlabel('PSF FWHM (mm)  [0 = 組織分率効果のみ]');a.set_ylabel('ΔSUVR (%)');a.set_xlim(-0.3,9.3)
a.set_title('解像度依存性は小さい（固定CTX VOI）\ncT=2.0, cW=2.0',fontsize=10,loc='left')
fig.tight_layout();fig.savefig('fig/v3_P1_CL_bias.png',dpi=150)
print('ok')
