"""tau from the two low-l EE tables (A_s e^-2tau fixed) and lensing amplitudes relative to the Planck 2018 best fit. Compare with the published numbers."""
import sys; sys.path.insert(0,__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/cosmology/setup')
from fitlib import *
def main():
    pl=pool(4,1); base={**BASE,**PREC['fit'],**NU['m06'],'H0':67.32,'omega_b':.022383,'omega_cdm':.12011,'n_s':.96605}
    T=np.arange(.01,.1101,.01); par=[({**base,'tau_reio':float(t),'A_s':1.88e-9*np.exp(2*t),'l_max_scalars':200,'non_linear':'none','lensing':'yes','modes':'s'},F+'/class_ref') for t in T]
    for p,_ in par: p.pop('hmcode_version'); 
    par.append(({**base,'tau_reio':.0543,'ln10^{10}A_s':3.0448},F+'/class_ref')); R=pl.starmap(theory,par,chunksize=1); L=Likes(['lowEE','lowEEsroll2'])
    for k in ('lowEE','lowEEsroll2'):
        c=[]
        for r in R[:-1]: L.prov.t=r; c.append(L._lowE({'A_planck':1.},k))
        from scipy.interpolate import CubicSpline
        g=np.linspace(T[0],T[-1],4001); y=CubicSpline(T,c)(g); w=np.exp(-.5*(y-y.min())); w/=w.sum(); q=np.cumsum(w); m=(w*g).sum()
        print(k,'tau mean %.4f sd %.4f  median and 68%%: %s  mode %.4f'%(m,((w*(g-m)**2).sum())**.5,np.round(np.interp([.5,.16,.84],q,g),4),g[y.argmin()]),flush=True)
    t=R[-1]
    for k in ('actlens','pr4lens','pr3lens'):
        L=Likes([k],fast=False); f=[]
        A=np.array([.9,.95,1.,1.05,1.1])
        for a in A: s=dict(t); s['pp']=t['pp']*a; f.append(L.chi2s({'A_planck':1.},s,exact=True)[k])
        p=np.polyfit(A,f,2); print(k,'A_lens = %.3f +- %.3f  chi2(A=1) %.2f'%(-p[1]/2/p[0],p[0]**-.5,f[2]),flush=True)
if __name__=='__main__': main()
