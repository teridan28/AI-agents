import sys, warnings, time, pickle; warnings.filterwarnings("ignore"); sys.path.insert(0, ".")
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import spearmanr, pearsonr
import cyanospectra as cs
from cyanospectra.reference import ReferenceLibrary
from cyanospectra.pigments import PIGMENT_BANDS
from cyanospectra.deconvolution import NNLSDeconvolver
from load import *

PIGS=["Chl","Car","PC","APC"]
wl,wc,_=WC
S={k.replace(" ","_",1):y for k,y in wc.items() if k!="Blank" and not np.isnan(y).all() and k!="HH 3_2"}

def make_lib(theta, struct):
    """theta -> parametric library. struct: {pig: n_bands}; theta per band: centre, fwhm, (rel height for bands >0)."""
    lib=ReferenceLibrary(version="calib",description="calibrated")
    i=0
    for p in PIGS:
        bands=[]
        for j in range(struct[p]):
            c=theta[i]; f=theta[i+1]; i+=2
            h=1.0
            if j>0: h=theta[i]; i+=1
            bands.append({"centre":c,"fwhm":f,"height":h})
        lib.add({"id":f"{p}_cal","pigment":p,"origin":"in vivo (calibrated)","method":"x","source":"x","bands":bands})
    return lib

def start_theta(struct, nominal):
    th=[];lo=[];hi=[]
    for p in PIGS:
        b0=nominal[p]
        for j in range(struct[p]):
            c,f,h=b0[j]
            th+= [c,f]; lo+=[c-12,f*0.5]; hi+=[c+12,f*2.0]
            if j>0: th.append(h/b0[0][2]); lo.append(0.15); hi.append(4.0)
    return np.array(th),np.array(lo),np.array(hi)

def resid_all(theta, struct, wl, Y):
    lib=make_lib(theta,struct)
    d=NNLSDeconvolver(library=lib,baseline="power_law",include_pe=False,select_model=False)
    out=[]
    for y in Y:
        s=d._solve(wl,y,PIGS); out.append(y-s["fitted"])
    return np.concatenate(out)

def calibrate(names, struct, nominal, nfev=25):
    Y=[S[n] for n in names]
    th0,lo,hi=start_theta(struct,nominal)
    t=time.time()
    r=least_squares(resid_all,th0,bounds=(lo,hi),args=(struct,wl,Y),max_nfev=nfev,x_scale=np.maximum(np.abs(th0),1.0)*0.1,diff_step=1e-3)
    return r.x,th0,r,time.time()-t

if __name__=="__main__":
    struct={p:len(PIGMENT_BANDS[p]) for p in PIGS}; print("bands per pigment:",struct)
    nominal={p:PIGMENT_BANDS[p] for p in PIGS}
    names=list(S)
    th0,_,_=start_theta(struct,nominal)
    r0=resid_all(th0,struct,wl,[S[n] for n in names]); print("nominal templates: RMSE over all spectra %.5f"%np.sqrt(np.mean(r0**2)))
    t=time.time(); resid_all(th0,struct,wl,[S[n] for n in names]); print("one evaluation %.2fs"%(time.time()-t))
    th,_,r,dt=calibrate(names,struct,nominal,nfev=30)
    print(f"calibrated in {dt:.0f}s, nfev={r.nfev}, status={r.status}, cost {r.cost:.5f}")
    rc=resid_all(th,struct,wl,[S[n] for n in names]); print("calibrated templates: RMSE %.5f"%np.sqrt(np.mean(rc**2)))
    pickle.dump((struct,th),open("theta_full.pkl","wb"))
    i=0
    for p in PIGS:
        for j in range(struct[p]):
            c,f=th[i],th[i+1]; i+=2; h=1.0
            if j>0: h=th[i]; i+=1
            c0,f0,h0=nominal[p][j]
            print(f"  {p:4s} band{j}: centre {c0:6.1f} -> {c:6.1f} | FWHM {f0:5.1f} -> {f:5.1f} | rel.height {h0/nominal[p][0][2]:.2f} -> {h:.2f}")
