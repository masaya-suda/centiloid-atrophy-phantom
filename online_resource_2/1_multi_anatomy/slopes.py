"""dCL per 1% CTX GM loss (fixed native VOI) for each anatomy directory given; FWHM/cW/CL grid; four tracers."""
import sys, json, numpy as np
TR={'flutemetamol':(121.42,-121.16),'PiB':(100/1.067,-100*1.009/1.067),'florbetaben':(153.4,-154.9),'florbetapir':(175.56,-182.64)}
def run(R):
    loss={n:100*(1-R[n]['CTX_GM_ml']/R['F0']['CTX_GM_ml']) for n in R}
    def s(n,f,cT,cW):
        g=lambda r:cT*R[n][f'{f}|cer|{r}']+R[n][f'{f}|cbl|{r}']+cW*R[n][f'{f}|wm|{r}']; return g('CTX')/g('WC')
    out={}
    for tr,(a,b) in TR.items():
        for f in [4,6,8]:
            for cW in [1.5,2.0,2.5]:
                for CL in [0,25,100]:
                    t=(CL-b)/a; lo,hi=0,40
                    for _ in range(80):
                        x=(lo+hi)/2
                        if s('F0',f,x,cW)<t: lo=x
                        else: hi=x
                    s0=s('F0',f,x,cW); cs=[n for n in R if n!='F0' and not n.startswith('F4_V')]
                    X=[loss[n] for n in cs]; Y=[a*(s(n,f,x,cW)-s0) for n in cs]; p=np.polyfit(X,Y,1)
                    out[f'{tr}|{f}|{cW}|{CL}']=dict(slope=round(p[0],4),R2=round(np.corrcoef(X,Y)[0,1]**2,4),C20=round(a*(s('C20',f,x,cW)-s0),3),C20_loss=round(loss['C20'],2),cT=round(x,3))
    return out
if __name__=='__main__':
    allr={}
    for D in sys.argv[1:]:
        R=json.load(open(D+'/native_components.json')); allr[D]=run(R)
    json.dump(allr,open('slopes_all.json','w'),indent=1)
    for key in ['flutemetamol|6|2.0|0','flutemetamol|6|2.0|25','flutemetamol|6|2.0|100','PiB|6|2.0|100','florbetaben|6|2.0|100','florbetapir|6|2.0|100']:
        print(key,[ (D.split('/')[-1],allr[D][key]['slope'],allr[D][key]['R2']) for D in allr])
