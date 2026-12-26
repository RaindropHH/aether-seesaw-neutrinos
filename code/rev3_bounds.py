"""Version 3. Smallest c2 that keeps the preferred frame stable, for a khronon and for a general vector with c1 -> 0,
with the expansion rate rescaled by c2 and the best-fit densities of the cosmology paper (cosmology/). c13=0, c14 -> 0.
x(z)=2 W/(3 (rho+P)), bound c2 > x/(1-1.5 x). Khronon: W=W0=-(1/3)<D eps w>; vector: W0-(1/3)<D q w^2/v>.
Output: rev3_bounds.out, rev3_bounds.npz"""
import numpy as np, os, json
H_=os.path.dirname(os.path.abspath(__file__)); out=open(H_+'/rev3_bounds.out','w')
def pr(*a): print(*a); print(*a,file=out)
K=8.617333262e-5; T0=(4/11)**(1/3)*2.7255*K*(3.044/3)**.25; OG=2.4729793e-5; ONU=OG*7/8*(4/11)**(4/3)*3.044/3
q=np.linspace(1e-4,45,20001); dq=q[1]-q[0]; f=1/(np.exp(q)+1); fp=-np.exp(q)*f*f; NRM=7*np.pi**4/120; D21,D31=7.388e-5,2.509e-3; M=2.4e18
def mp(d,mu): return np.sqrt(d/2*(mu+D31-np.array([0,D21,D31])))
def bound(z,d,mu,wb,wc):
    a=1/(1+z); r=P=W=I=0; g=lambda h:h.sum()*dq/NRM*ONU
    for m in mp(d,mu)/T0:
        Q=np.sqrt((d*q/2)**2+(a*m)**2); s=(a*m)**2/(Q+d*q/2); e=q-s; v=1+d*s/(2*Q); w=s*s*(1+d/2)/(Q*q)     # w written without cancellation
        r+=g(q*q*f*e); P+=g(q**3*f*v)/3; W+=-g(q**3*fp*e*w)/3; I+=-g(q**3*fp*q*w*w/v)/3
    x=2/3*np.array([W,W+I])/((wb+wc)*a+4/3*OG+r+P); return x/(1-1.5*x)
def dens(n):
    p=json.load(open(H_+f'/../cosmology/fit_profiles/results/CMB+desi__hm15__{n}__x=0.0001.json'))['params']; return p['omega_b'],p['omega_cdm']
Z=np.concatenate([[0],np.geomspace(.03,3e4,300)]); S={}
for l,d,mu,n in (('A',1e-2,0.,'A'),('B',1e-2,.1,'B'),('delta=5e-6 mu0^2=0',5e-6,0.,'A'),('delta=0.05 mu0^2=0',5e-2,0.,'A')):
    y=np.array([bound(z,d,mu,*dens(n)) for z in Z]); S[l]=y; i,j=y.argmax(0); un=Z[y[:,0]>0]
    pr(f'{l:20s} khronon c2 > {y[i,0]:.3e} (worst z={Z[i]:.0f}, unstable-side W>0 for z>{un.min():.1f}); vector c1->0 c2 > {y[j,1]:.3e} (worst z={Z[j]:.0f}); sqrt(c2) M = {np.sqrt(y[i,0])*M:.1e} GeV; m\' = {np.round(mp(d,mu)*1e3,2)} meV')
np.savez(H_+'/rev3_bounds.npz',Z=Z,A=S['A'],B=S['B'])
