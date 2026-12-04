"""Experiment: do calibrated band shapes give better ratios than the nominal templates? (answer: no, see README).
Run from this folder:  IZRAEL_DATA=<folder with the 3 xlsx> python calib_cv.py   (~1 min)"""
import sys, warnings, time, pickle; warnings.filterwarnings("ignore"); sys.path.insert(0, ".")
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import spearmanr, pearsonr
from calib_exp import *   # S, wl, make_lib, resid_all, PIGS, struct helpers
from cyanospectra.deconvolution import NNLSDeconvolver

struct={p:len(PIGMENT_BANDS[p]) for p in PIGS}; nominal={p:PIGMENT_BANDS[p] for p in PIGS}
wlp,pb,dil=PB; wlc,ch,_=CH
def extraction(n):
    k=n.replace("_"," ",1); y=ch[k]; a470,a665,a720=at(wlc,y,470),at(wlc,y,665),at(wlc,y,720)
    chl=12.9447*(a665-a720); car=(1000*(a470-a720)-2.86*chl)/221
    cc= car/chl if max(a470,a665)<=2.5 else np.nan
    yp=pb.get(k); ap=np.nan
    if yp is not None and not np.isnan(at(wlp,yp,615)):
        a615,a652,p720=at(wlp,yp,615),at(wlp,yp,652),at(wlp,yp,720)
        if max(a615,a652)<=3.0:
            pc=((a615-p720)-0.474*(a652-p720))/5.34; apc=((a652-p720)-0.208*(a615-p720))/5.09; ap=apc/pc
    return cc,ap
EXT={n:extraction(n) for n in S}

def theta0(shift,fw):
    th=[];lo=[];hi=[]
    for p in PIGS:
        b0=nominal[p]
        for j in range(struct[p]):
            c,f,h=b0[j]; th+=[c,f]; lo+=[c-shift,f/fw]; hi+=[c+shift,f*fw]
            if j>0: th.append(h/b0[0][2]); lo.append(0.15); hi.append(4.0)
    return np.array(th),np.array(lo),np.array(hi)

def cal(names,shift,fw,nfev=25):
    th0,lo,hi=theta0(shift,fw)
    if shift==0: return th0
    r=least_squares(resid_all,th0,bounds=(lo,hi),args=(struct,wl,[S[n] for n in names]),max_nfev=nfev,x_scale=np.maximum(np.abs(th0),1)*0.1,diff_step=1e-3)
    return r.x

def evaluate(theta,names):
    lib=make_lib(theta,struct); d=NNLSDeconvolver(library=lib,baseline="power_law",include_pe=False,select_model=False)
    out={}
    for n in names:
        s=d._solve(wl,S[n],PIGS); w=dict(zip(PIGS,s["w"])); rm=np.sqrt(np.mean((S[n]-s["fitted"])**2))
        out[n]=(w["Car"]/w["Chl"] if w["Chl"]>0 else np.nan, w["APC"]/w["PC"] if w["PC"]>0 else np.nan, rm)
    return out

names=list(S); cult=lambda n:n.split("_")[1]
settings=[("nominal templates (no calibration)",0,1.0),("calibration, +-5 nm, FWHM x/ 1.3",5,1.3),("calibration, +-8 nm, FWHM x/ 1.6",8,1.6),("calibration, +-12 nm, FWHM x/ 2.0",12,2.0)]
res={}
for lab,shift,fw in settings:
    held={}
    for hold in ("1","2","3"):
        train=[n for n in names if cult(n)!=hold]; test=[n for n in names if cult(n)==hold]
        th=cal(train,shift,fw); held.update(evaluate(th,test))
    res[lab]=held
    nm=[n for n in names]
    rm=np.sqrt(np.mean([held[n][2]**2 for n in nm]))
    def stat(idx):
        x=np.array([held[n][idx] for n in nm]); y=np.array([EXT[n][idx] for n in nm]); m=~np.isnan(y)&~np.isnan(x)
        x,y,nn=x[m],y[m],np.array(nm)[m]; cond=np.array([n.split("_")[0] for n in nn]); rx,ry=x.copy(),y.copy()
        for c in set(cond): rx[cond==c]-=x[cond==c].mean(); ry[cond==c]-=y[cond==c].mean()
        return pearsonr(x,y)[0],spearmanr(x,y)[0],spearmanr(rx,ry)[0],len(x)
    c=stat(0); a=stat(1)
    print(f"{lab:40s} held-out RMSE {rm:.5f} | Car/Chl: Pearson {c[0]:.2f} Spearman {c[1]:.2f} within {c[2]:.2f} | APC/PC: Pearson {a[0]:.2f} Spearman {a[1]:.2f} within {a[2]:.2f} (n={c[3]},{a[3]})")
pickle.dump(res,open("cv_res.pkl","wb"))
