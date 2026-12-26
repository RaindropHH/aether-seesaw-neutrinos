"""pipeline test and centre points for the accuracy test: best fits of CMB+DESI with class_aether (4 models), 6 processes x 4 threads"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json,pickle; sys.path.insert(0,CROOT+'/setup'); from fitlib import *
AE=F+'/class_aether'
if __name__=='__main__':
    L=Likes(COMBO['CMB']+['desi']); pl=pool(12,2); out={}
    base={**BASE,**PREC['fit']}
    M={'GR massless':{**NU['massless']},'GR 0.06':{**NU['m06']},'c2=2.5e-3, massless':{**NU['massless'],'ae_c2':2.5e-3},'B c2=2.6e-3':{'ae_mu0sq':.1,'N_ncdm':1,'ae_c2':2.6e-3}}
    for n,v in M.items():
        r=minimise(L,pl,{**base,**v},class_dir=AE); out[n]=r; print(n,'chi2 %.2f (smooth lowE %.2f)'%(r['chi2_total'],r['chi2_total_smooth_lowE']),{k:round(x,2) for k,x in r['chi2'].items()},{k:round(x,5) for k,x in r['params'].items()},{k:round(x,4) for k,x in r['derived'].items()},'%.0fs'%r['seconds'],flush=True)
    json.dump(out,open('fitpts.json','w'),default=float)
