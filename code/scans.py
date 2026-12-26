"""Global fits and parameter scans on real data. Writes scans.npz and scans.out"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, multiprocessing as mp, sys
from data_fits import *
J,DB,K,DC,S=JUNO(),DayaBay(),KamLAND(),DeepCore(),Solar(); EXP=dict(JUNO=J,DayaBay=DB,KamLAND=K,DeepCore=DC,Solar=S)
P0=dict(s12=.3036,s13=.0217,s23=.51,d21=7.40e-5,d31=2.49e-3); ST=dict(s12=.004,s13=.0005,s23=.04,d21=6e-7,d31=2e-5)
def chi(names,kw,osc): 
    m=Model(**kw,**osc); return sum(EXP[n].chi2(m) for n in names)
def minimise(f,x0,st,it=6,tol=1e-3):
    """Newton with finite-difference Hessian and step control, x in units of st"""
    x=np.zeros(len(x0)); F=lambda x:f(np.asarray(x0)+x*st); c=F(x); n=len(x)
    for _ in range(it):
        I=np.eye(n); fp=np.array([F(x+i) for i in I]); fm=np.array([F(x-i) for i in I]); g=(fp-fm)/2; H=np.diag(fp+fm-2*c)
        for i in range(n):
            for j in range(i): H[i,j]=H[j,i]=F(x+I[i]+I[j])-fp[i]-fp[j]+c
        w,Q=np.linalg.eigh(H); dx=-(Q/np.maximum(np.abs(w),.02))@(Q.T@g); dx*=min(1,6/np.abs(dx).max()); s=1.
        while s>.05:
            cn=F(x+s*dx)
            if cn<=c: break
            s/=2.5
        else: 
            k=np.argmin(np.r_[fp,fm]); cb=np.r_[fp,fm][k]
            if cb<c: x=x+np.r_[I,-I][k]; c=cb; continue
            break
        d=c-cn; x=x+s*dx; c=cn
        if d<tol: break
    return np.asarray(x0)+x*st,c,np.linalg.pinv(H/2)*np.outer(st,st)
DCP=None    # DeepCore chi2 profile in dm31 (theta23 profiled), used in the no-loop delta scans where the S admixture at >3 GeV is < 1e-4
def fitlow(a):
    kw,x0=a; low=['s12','s13','d21','d31']; st=np.array([ST[p] for p in low]); f0=lambda o:chi(('JUNO','DayaBay','KamLAND','Solar'),kw,o)+np.polyval(DCP,o['d31']*1e3)
    def f(x):
        o=dict(P0); o.update(zip(low,x)); return f0(o) if 0<o['s12']<1 and 0<=o['s13']<.3 else 1e6
    try: x,c,cov=minimise(f,x0,st,it=5)
    except Exception as e: return None,np.nan,None,repr(e)
    o=dict(P0); o.update(zip(low,x)); d={n:EXP[n].chi2(Model(**kw,**o)) for n in ('JUNO','DayaBay','KamLAND','Solar')}; d['DeepCore']=np.polyval(DCP,o['d31']*1e3); return x,c,cov,d
def dcprof(d): return fit((('DeepCore',),dict(kind='3nu'),['s23'],[.51])) if d is None else min(DC.chi2(Model('3nu',**{**P0,'d31':d,'s23':q})) for q in np.linspace(.42,.60,10))
def fit(a):
    names,kw,par,x0=a; st=np.array([ST[p] if p in ST else .02 for p in par])
    def f(x):
        o=dict(P0); o.update(zip(par,x)); k=dict(kw)
        if 'n' in o: k['n']=o.pop('n')
        if not(0<o['s12']<1 and 0<=o['s13']<.3 and 0<o['s23']<1): return 1e6
        return chi(names,k,o)
    try: x,c,cov=minimise(f,x0,st)
    except Exception as e: return None,np.nan,None,repr(e)
    o=dict(P0); o.update(zip(par,x)); k=dict(kw)
    if 'n' in o: k['n']=o.pop('n')
    return x,c,cov,{n:EXP[n].chi2(Model(**k,**o)) for n in names}
def chi1(nm,E0,n,par,x):
    o=dict(P0); o.update(zip(par,x)); return chi(nm,dict(kind='3nu',E0=E0,n=n+1e-9),o)
if __name__=='__main__':
    out=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'scans.out'),'w'); pr=lambda *a:(print(*a,flush=True),print(*a,file=out,flush=True))
    ALL=tuple(EXP); full=['s12','s13','s23','d21','d31']; x0=[P0[p] for p in full]; pool=mp.Pool(36); res={}
    pr('== 1. three-flavour fit to the real data (NO, IO), massive neutrinos')
    xi=list(x0); xi[4]=-2.42e-3
    r=pool.map(fit,[(ALL,dict(kind='3nu'),full,x0),(ALL,dict(kind='3nu'),full,xi)]); ndof=156+234-26+len(K.e)+128+6-5
    for t,(x,c,cov,d) in zip(('NO','IO'),r): pr(f'   {t}: chi2={c:.3f}  '+' '.join(f'{p}={v:.5g}+-{e:.2g}' for p,v,e in zip(full,x,np.sqrt(np.diag(cov)))),{k:round(v,2) for k,v in d.items()})
    xb,c0=r[0][0],r[0][1]; cio=r[1][1]; res.update(xb=xb,c0=c0,cio=cio,xio=r[1][0])
    pr('== 2. aether seesaw, benchmarks refitted (all five oscillation parameters free)')
    B=[(1e-2,0,None),(1e-2,0,39.1),(1e-2,.1,39.1),(5e-6,0,None),(2.8e-2,0,39.1)]
    for (d,mu,ln),(x,c,cov,dd) in zip(B,pool.map(fit,[(ALL,dict(kind='as',delta=d,mu02=mu,lnL=ln),full,list(xb)) for d,mu,ln in B])): pr(f'   d={d:g} mu0^2={mu:g} ln={ln}: chi2-chi2(3nu)={c-c0:+.2e}  best fit',np.array(x))
    gd=np.linspace(2.25e-3,2.75e-3,18); y=np.array(pool.map(dcprof,gd)); DCP=np.polyfit(gd*1e3,y,4); pool.close(); pool=mp.Pool(36); xl=[xb[0],xb[1],xb[3],xb[4]]; b3=fitlow((dict(kind='3nu'),xl)); cl=b3[1]
    pr(f'   DeepCore profile in dm31: polynomial residual {np.abs(np.polyval(DCP,gd*1e3)-y).max():.3f}; 3nu chi2 with this shortcut {cl:.3f} (full {c0:.3f})')
    pr('== 3. delta scan, oscillation parameters refitted at each point')
    sc={}; lgm={}
    for mu in (0.,.1):
        g=np.concatenate([np.log10((mu+2.5e-3)/2.5e-3)+np.arange(-14.75,-11.2,.25),[-9,-6,-4]]); lgm[mu]=g
        q=pool.map(fitlow,[(dict(kind='as',delta=10**l,mu02=mu),xl) for l in g],chunksize=1); sc[mu]=np.array([a[1]-cl for a in q])
        pr(f'   mu0^2={mu:g}, no loop term'); 
        for l,a in zip(g,q): pr(f'      log10 d={l:6.2f}  dchi2={a[1]-cl:9.3f}  ',{k:round(v-b3[3][k],2) for k,v in a[3].items()} if isinstance(a[3],dict) else a[3])
    res.update(lga=lgm[0.],lgb=lgm[.1],sc0=sc[0.],sc1=sc[.1])
    g2=np.array([-3,-2,-1.5,-1,-.5,0,.5,1.]); q=pool.map(fit,[(ALL,dict(kind='as',delta=10**l,lnL=39.1),full,list(xb)) for l in g2],chunksize=1); res.update(lg2=g2,sl=np.array([a[1]-c0 for a in q]))
    pr('   mu0^2=0 with loop term, ln=39.1 (delta>1 is outside the draft theory, shown only to see where DeepCore becomes sensitive)')
    for l,a in zip(g2,q): pr(f'      log10 d={l:6.2f}  dchi2={a[1]-c0:9.3f}')
    pr('== 4. mu0^2 dependence of the oscillation-only lower edge of delta')
    mus=np.array([0,1e-2,.1,1,10]); lo=[]
    for mu in mus:
        gg=np.log10((mu+2.5e-3)/2.5e-3)+np.arange(-14.6,-12.4,.3); q=pool.map(fitlow,[(dict(kind='as',delta=10**l,mu02=mu),xl) for l in gg],chunksize=1); y=np.array([a[1]-cl for a in q]); i=np.where(y>3.84)[0]
        i=i.max() if len(i) else -1; e=gg[i]+(3.84-y[i])/(y[i+1]-y[i])*(gg[i+1]-gg[i]); lo.append(e); pr(f'   mu0^2={mu:g}: log10 d(95%) = {e:.2f}, i.e. d > {10**e:.1e}')
    res.update(mus=mus,lo=np.array(lo))
    pr('== 5. test of the L/E law on data: phase = dm2 L/(2 E0) (E/E0)^n, massive or aether predict n=-1')
    MEV=4e6; GEV=2e10
    jobs=[(('JUNO',),MEV,['s12','d21','n'],[.3036,7.4e-5,-1]),(('KamLAND',),MEV,['s12','d21','n'],[.31,7.5e-5,-1]),(('DayaBay',),MEV,['s13','d31','n'],[.0217,2.5e-3,-1]),(('DeepCore',),GEV,['s23','d31','n'],[.51,2.45e-3,-1]),(('JUNO','DayaBay','KamLAND','DeepCore'),MEV,full+['n'],list(xb)+[-1])]
    EN=[]
    for (nm,E0,par,x),(xx,c,cov,d) in zip(jobs,pool.map(fit,[(nm,dict(kind='3nu',E0=E0,n=-1.0000001),par,x) for nm,E0,par,x in jobs])):
        cm=fit((nm,dict(kind='3nu'),par[:-1],x[:-1]))[1]; EN.append((xx[-1],np.sqrt(cov[-1,-1]))); pr(f'   {"+".join(nm):36s} n = {xx[-1]:+.4f} +- {np.sqrt(cov[-1,-1]):.4f}   chi2(n=-1)-chi2(best)={cm-c:.2f}')
    res['EN']=np.array(EN)
    for nm,E0,par,x in jobs[:4]:
        k=1 if par[1] in('d21','d31') else 1; base=fit((nm,dict(kind='3nu'),par[:-1],x[:-1]))[1]; t=[]
        for n in (0.,1.):
            # scan dm2 widely, because the best point can be far from the standard one
            gr=np.geomspace(.1,5,72)*x[1]; ang=par[0]; q=pool.starmap(chi1,[(nm,E0,n,par,[a,d]) for d in gr for a in ((.1,.2,.3,.4,.5) if ang!='s13' else (.005,.01,.015,.0217,.03,.04))]); t.append(min(q)-base)
        pr(f'   {nm[0]:10s}: energy-independent phase (n=0) dchi2 = {t[0]:.1f} ;  phase ~ L E (n=+1) dchi2 = {t[1]:.1f}')
    np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)),'scans.npz'),**res)
