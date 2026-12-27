"""Toy check of 'a constant counterterm cannot cancel the aligned term at all energies': one average flavour shift, power-law weight tuned so that the uncancelled dilution is 749."""
import numpy as np, io, contextlib
src=open(__file__.replace('v4_counter','v3_ice')).read().split('# ---- speed running')[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
E=np.geomspace(6e4,2e6,31); L=np.array([ell(e,.01) for e in E]); base=2*E**2*.01/(16*np.pi**2*v*v)
def cc(s,w,sg,src,t):
    f0=f(0,1e5,0,src); g=np.geomspace(1e-33,1e-26,281); y=[abs((w[:,None]*np.array([f(sg*c,e,q,src) for e,q in zip(E,s)])).sum(0)-f0).max() for c in g]; i=int(np.argmax(np.array(y)>=t)); return np.nan if i==0 else np.exp(np.interp(t,[y[i-1],y[i]],np.log(g[i-1:i+1])))
for src in((1/3,2/3,0),(.42,.58,0)):
    for sg in(1,-1):
        best=None
        for gam in np.arange(1.2,4.6,.2):
            w=E**(1-gam); w/=w.sum(); a=cc(0*E,w,sg,src,.15); r=cc(base*L,w,sg,src,.15)/a
            if best is None or abs(r-749)<abs(best[1]-749): best=(gam,r,w,a)
        gam,r,w,a=best; o=[(cc(base*(L-k),w,sg,src,.15)/a,1-k/ell(1e5,.01)) for k in np.linspace(12.5,16,15)]; m=min(o); print('source %.2f sign %+d: weight E^-%.1f dE gives dilution %.0f; smallest with a constant counterterm %.0f at r(100 TeV)=%.2f -> c_crit %.1e'%(src[0],sg,gam,r,*m,2e-31*m[0]))
