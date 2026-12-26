"""Revision item 1. Stability of the aligned aether u = cosmic rest frame, with the relic neutrinos on the light branch.
Homogeneous tilt u=(sqrt(1+v^2), v). Light branch in the u frame: w = e(q) = q - eta(q). Lorentz covariance fixes E(p,v) at fixed canonical momentum p.
Aether equation (c13=0): c14[v''+3Hv'+(2H^2+Hd)v] = 3 c2 Hd v + W v/M^2,  W = -sum n <d2E/dv2>.  Output: rev_tilt.out, rev_tilt.npz"""
import numpy as np, os
from core import *
H_=os.path.dirname(os.path.abspath(__file__)); out=open(H_+'/rev_tilt.out','w')
def pr(*a): print(*a); print(*a,file=out)
M=2.435e27; T0=1.95*8.617333e-5; H0=67.7e3/3.0857e22*HBARC/2.99792458e8          # reduced Planck mass, T_nu, H0 in eV
def d2E(p,mp,d):
    """angle-averaged d^2E/dv^2 at v=0 (eV), closed form, written so that the large-p cancellation is explicit"""
    R=np.sqrt((d*p/2)**2+mp**2); eta=mp**2/(d*p/2+R); e1=-d/2+d*d*p/(4*R); e2=d*d/(4*R)-(d*d*p/4)**2/R**3
    E2=-eta/2+eta**2/(3*p)-e1*p/3+e1*eta/3-e1*p/2+e1*eta-e1*eta**2/(3*p)+e1**2*p/3-e1**2*eta/3-e2*(p-eta)**2/6
    return 2*E2
pr('== 1. closed form against a brute-force generalised eigenproblem of the tilted 4x4 Weyl system (m\'=1)')
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex); I2=np.eye(2)
def Etilt(p,mu,v,d):
    pv=p*(np.sqrt(1-mu*mu)*sx+mu*sz); g=np.sqrt(1+v*v); U=g*I2+v*sz        # sigmabar.P = E + sigma.p ; sigmabar.u = g + v sigma_z ; u.P = gE - v p mu
    B=np.block([[I2,0*I2],[0*I2,(1+d)*I2-d*g*U]]); A=np.block([[-pv,U],[U,-(1+d)*pv-d*v*p*mu*U]])
    L=np.linalg.cholesky(B); Li=np.linalg.inv(L); w=np.linalg.eigvalsh(Li@A@Li.conj().T); e0=p-(d*p/2+np.sqrt((d*p/2)**2+1))+d*p
    return w[np.argmin(abs(w-e0))]
x,wx=np.polynomial.legendre.leggauss(12)
for d in (1e-2,):
    r=[];b=[]
    for p in (3.,10.,30.,100.,300.):
        h=.02; b.append(.5*sum(wi*(Etilt(p,m,h,d)-2*Etilt(p,m,0,d)+Etilt(p,m,-h,d))/h**2 for m,wi in zip(x,wx))); r.append(d2E(p,1.,d))
    pr(f'   delta={d}: p/m\' = 3,10,30,100,300   closed form {np.round(r,4)}   brute force {np.round(b,4)}')
pr('   delta->0 check, p/m\'=1,10,30: ',np.round(d2E(np.array([1.,10,30]),1.,1e-9),4),' expected -(1-2m\'/3p) =',np.round(-(1-2/3/np.array([1.,10,30])),4))
X=np.linspace(.02,25,1500); FX=X**2/(np.exp(X)+1); dX=X[1]-X[0]
def W(z,mps,d):
    """-sum_i int 2 d3p/(2pi)^3 f d2E/dv2, eV^4 (nu + nubar)"""
    T=T0*(1+z); return -sum(2/(2*np.pi**2)*T**3*np.sum(FX*d2E(X*T,q,d))*dX for q in mps if q>0)
def hub(z,Om=.31,Or=9.1e-5):
    a=1/(1+z); r,m=Or/a**4,Om/a**3; E2=r+m+1-Om-Or; return H0*np.sqrt(E2),-(4*r+3*m)/2/E2      # H, Hd/H^2
def portal(d,mu,o=BEST):
    M2=np.array([0,o['d21'],o['d31']]); return np.sqrt(d/2*(mu+M2.max()-M2))
Z=np.geomspace(1e-2,3e4,240)
def scan(d,mu):
    mp=portal(d,mu); w=np.array([W(z,mp,d) for z in Z]); h=np.array([hub(z) for z in Z]); return w,h[:,0],h[:,1]
def growth(d,mu,c14,c2,z1=1e5):
    """ln of the growth factor of a tilt from z1 to today, by the Riccati form g=v'/v (N=ln a)"""
    mp=portal(d,mu); N=np.linspace(-np.log(1+z1),0,1501); zz=np.exp(-N)-1; ww=np.array([W(z,mp,d) for z in zz]); hh=np.array([hub(z) for z in zz]); k=(3*c2*hh[:,1]+ww/(M*hh[:,0])**2)/c14-(2+hh[:,1]); f=3+hh[:,1]
    G=0; gm=0; run=0     # quasi-static growing root g=-f/2+sqrt(f^2/4+k)
    g=np.where(f**2/4+k>0,-f/2+np.sqrt(np.maximum(f**2/4+k,0)),-f/2); dN=N[1]-N[0]
    for gi in g: run=max(run+gi*dN,0); gm=max(gm,run)
    return gm,g.max()
pr('== 2. required c2 (stability at every z, c14 -> 0): 3 c2 |Hd| > W/M^2')
req={}
for nm,d,mu in (('A',1e-2,0.),('B',1e-2,.1),('small delta',5e-6,0.),('',5e-6,.1),('',1e-3,.1),('',1e-3,1.),('',5e-2,0.)):
    w,h,hd=scan(d,mu); q=w/(3*M**2*h**2*np.abs(hd)); i=q.argmax(); req[(d,mu)]=q[i]; un=Z[w>0]
    pr(f'   {nm:12s} delta={d:g} mu0^2={mu:g}: c2 > {q[i]:.2e} (worst at z={Z[i]:.0f}); tachyonic for z={un.min():.1f}-{un.max():.0f}; Sum m\'={portal(d,mu).sum():.4f} eV; sqrt(c2) M = {np.sqrt(q[i])*M/1e9:.1e} GeV')
pr('== 3. growth of a small tilt')
for nm,d,mu in (('A',1e-2,0.),('B',1e-2,.1)):
    for F in (1e14,1e17,1e20): c=(F/M)**2; pr(f'   {nm}: F={F/1e9:.0e} GeV (c14=c2=F^2/M^2={c:.1e}): largest growth rate/H = {growth(d,mu,c,c)[1]:.1e}')
    for c14,c2 in ((2.5e-5,2.5e-5),(2e-7,3e-4),(2e-7,3e-3),(2e-8,3e-3)): g=growth(d,mu,c14,c2); pr(f'   {nm}: c14={c14:g} c2={c2:g}: max growth rate/H={g[1]:.2g}, total growth factor e^{g[0]:.1f} = 10^{g[0]/np.log(10):.1f}')
pr('== 4. required c2 as a function of the offset, delta=0.01 and 1e-3 (limit from cosmology c2 < 0.095, 1802.04303 Eq. 3.17)')
G=np.array([0,1e-2,.03,.1,.3,1.])
for d in (1e-2,1e-3):
    t=[]
    for mu in G: w,h,hd=scan(d,mu); t.append((w/(3*M**2*h**2*np.abs(hd))).max())
    pr(f'   delta={d:g}: mu0^2={G} -> c2 >',' '.join(f'{x:.1e}' for x in t),'; sum m\' =',' '.join(f'{portal(d,mu).sum():.3f}' for mu in G),'eV')
np.savez(H_+'/rev_tilt.npz',Z=Z,qA=(lambda r:r[0]/(3*M**2*r[1]**2*np.abs(r[2])))(scan(1e-2,0.)),qB=(lambda r:r[0]/(3*M**2*r[1]**2*np.abs(r[2])))(scan(1e-2,.1)))
