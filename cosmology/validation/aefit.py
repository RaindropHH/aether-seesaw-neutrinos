"""Helpers for fits with class_aether. c2crit(): smallest stable c2, same definition as in CLASS (background.c), ~2 ms.
theory(): drop-in for fitlib.theory. Input 'ae_x' instead of 'ae_c2' means c2=(1+ae_x)*c2_crit(omega_b,omega_cdm,mu0sq,delta). Use: import fitlib,aefit; fitlib.theory=aefit.theory (spawn-safe if aefit is on sys.path/PYTHONPATH)."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,os; sys.path.insert(0,CROOT+'/setup')
import numpy as np
KB=8.617333262e-5; TG=2.7255; NEFF=3.044
_y,_w=np.polynomial.laguerre.laggauss(24); _f=1/(np.exp(_y)+1); _W=_w*np.exp(_y)*_y**2*_f/(7*np.pi**4/120); _D=-_y/(1+np.exp(-_y))
def mprime(mu0sq,delta=.01,dm21=7.388e-5,dm31=2.509e-3): return np.sqrt(delta/2*(mu0sq+dm31-np.array([0,dm21,dm31])))
def c2crit(omega_b,omega_cdm,mu0sq=.1,delta=.01,N_ncdm=1,mprime_eV=None,full=False):
    m=mprime(mu0sq,delta) if mprime_eV is None else np.atleast_1d(mprime_eV); m=np.array([m.mean()]) if N_ncdm==1 else m
    og=2.4729793e-05*(TG/2.7255)**4; onu=og*7/8*(4/11)**(4/3)*NEFF/len(m); T0=(4/11)**(1/3)*TG*KB*(NEFF/3)**.25
    la=np.linspace(-np.log(3e4),0,1500); a=np.exp(la)[:,None]; r=0;w0=0
    for x in m/T0:
        R=np.sqrt((delta*_y/2)**2+(a*x)**2); s=(a*x)**2/(R+delta*_y/2); e=_y-s; v=1+delta*s/2/R; w=s*s*(1+delta/2)/(R*_y); r=r+onu*(_W*(e+_y*v/3)).sum(1); w0=w0-onu/3*(_W*_D*e*w).sum(1)
    X=2/3*w0/((omega_b+omega_cdm)*a[:,0]+4/3*og+r); i=int(np.argmax(X)); xm=X[i]
    if 0<i<len(X)-1: xm=X[i]-.125*(X[i+1]-X[i-1])**2/(X[i+1]-2*X[i]+X[i-1])
    c=xm/(1-1.5*xm); return (c,np.exp(-la[i])-1) if full else c
def convert(par):
    p=dict(par)
    if 'ae_x' in p:
        x=float(p.pop('ae_x')); mp=p.get('ae_mprime'); mp=None if mp is None else [float(q) for q in str(mp).split(',')]
        p['ae_c2']=(1+x)*c2crit(float(p['omega_b']),float(p['omega_cdm']),float(p.get('ae_mu0sq',0.)),float(p.get('ae_delta',.01)),int(p.get('N_ncdm',3)),mp)
    return p
def theory(par,class_dir=CROOT+'/class_aether'):
    import importlib.util,fitlib; f=getattr(fitlib,'_theory0',None) or fitlib.theory
    if f is theory: raise RuntimeError('set fitlib._theory0 first')
    return f(convert(par),class_dir)
def install():
    """call once in the main process: import fitlib,aefit; aefit.install()"""
    import fitlib
    if fitlib.theory is not theory: fitlib._theory0=fitlib.theory; fitlib.theory=theory
