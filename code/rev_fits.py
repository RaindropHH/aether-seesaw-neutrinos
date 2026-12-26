"""Revision: refits of the benchmarks to the real data with the consistent cut-off Lambda=1e10 GeV (ln=18.2), and the probability-difference table. Output: rev_fits.out"""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, multiprocessing as mp
import scans as S
from scans import *
LN=np.log(1e10/125.)
if __name__=='__main__':
    out=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'rev_fits.out'),'w'); pr=lambda *a:(print(*a,flush=True),print(*a,file=out,flush=True))
    ALL=tuple(EXP); full=['s12','s13','s23','d21','d31']; x0=[P0[p] for p in full]; pool=mp.Pool(10)
    x,c0,cov,d=fit((ALL,dict(kind='3nu'),full,x0)); pr(f'massive neutrinos, NO: chi2={c0:.3f}',{k:round(v,2) for k,v in d.items()})
    B=[('A',1e-2,0.,None),('A',1e-2,0.,LN),('B',1e-2,.1,None),('B',1e-2,.1,LN),('upper edge',.059,0.,LN),('lower edge',5e-6,0.,LN)]
    for (n,de,mu,ln),(xx,c,cv,dd) in zip(B,pool.map(fit,[(ALL,dict(kind='as',delta=de,mu02=mu,lnL=ln),full,list(x)) for n,de,mu,ln in B])): pr(f'   {n:10s} d={de:g} mu0^2={mu:g} ln={ln if ln is None else round(ln,1)}: chi2-chi2(mass)={c-c0:+.2e}')
    MeV,GeV=1e6,1e9; g=[('reactor, 1.7-180 km',[(np.linspace(1.8,9,2000)*MeV,L,1.3,True) for L in (1.66,52.5,180)]),('T2K',[(np.linspace(.2,3,600)*GeV,295,1.3,a) for a in (0,1)]),('NOvA',[(np.linspace(.8,5,600)*GeV,810,1.42,a) for a in (0,1)]),
       ('atmospheric 1-100 GeV',[(np.geomspace(1,100,3000)*GeV,12742,2.64,a) for a in (0,1)]),('atmospheric 0.1-30 TeV',[(np.geomspace(100,3e4,3000)*GeV,12742,2.64,a) for a in (0,1)])]
    pr('largest |P_model-P_3nu|, all channels, both orderings; columns (delta,ln): (5e-6,none) (0.01,none) (0.01,18.2) (0.059,18.2)')
    for n,l in g: pr(f'   {n:24s}',' '.join(f'{max(np.abs(Model("as",delta=de,lnL=ln,d31=s).prob(E,L*KM,VCC_UNIT*V,bool(a))-Model("3nu",d31=s).prob(E,L*KM,VCC_UNIT*V,bool(a))).max() for E,L,V,a in l for s in (2.509e-3,-2.482e-3)):.1e}' for de,ln in ((5e-6,None),(1e-2,None),(1e-2,LN),(.059,LN))))
