"""Transverse (vector) tilt modes of u, relevant ONLY if u is a general Einstein-aether vector (absent in khronometric theory). c13=0, c14->0, k>>calH, metric vector perturbation
neglected (suppressed by calH^2/k^2):  [3c2(H^2-H')+c1 k^2] V = a^2/M^2 * W(s) V, s=gamma/k,
 W(s)=W0+DW(s), DW(s)=-Int 4pi q^4 f0,q w^2 <(1-mu^2)/2 * mu^2 v/(s^2+mu^2 v^2)> a^-4  -> W(0)=W_inf, W(inf)=W0.
Lab-frame Hamiltonian shift dH=q w n.V (same as the scalar mode with V_i=-d_i chi)."""
from aboltz import *; from scipy.optimize import brentq
xmu,wmu=np.polynomial.legendre.leggauss(400); xmu=.5*(1+xmu); wmu=.5*wmu
def parts(c,a):
    ep,v,w=c.disp(a); _,_,W0=c.rel(a); amp=-c.w*c.q*c.D*w**2/a**4
    def DW(s): return np.sum(amp*np.array([np.sum(wmu*(1-xmu**2)/2*xmu**2*vv/(s*s+xmu**2*vv*vv)) for vv in v])) if s>0 else np.sum(amp/(3*v))
    K=3*a*a*H100**2; H,dH=c.calH(a); return W0,DW,K,H,dH
xs=-np.linspace(np.log(1.01),np.log(5000),300)
for n,mu in (('A',0.),('B',.1)):
    m=portal(mu); c=Cosmo(mp=m,c2=.0024,nq=32); r=[]
    for x in xs: W0,DW,K,H,dH=parts(c,np.exp(x)); r.append((K*W0/(-3*dH),K*(W0+DW(0))/(-3*dH)))
    r=np.array(r); i,j=r.argmax(0); print(f'{n}: c2 needed, homogeneous (W0) {r[i,0]:.3e} at z={np.exp(-xs[i])-1:.0f};  sub-horizon transverse, c1->0 (W_inf) {r[j,1]:.3e} at z={np.exp(-xs[j])-1:.0f}')
print('B: e-folds of transverse modes, Int gamma dtau over the unstable epoch; c1=c14=2e-7 (luminal spin-1), and c1=0')
m=portal(.1)
for c2 in (2.5e-3,2.7e-3,2.9e-3,3.0e-3,3.2e-3,3.5e-3):
    c=Cosmo(mp=m,c2=c2,nq=24); out=[]
    P=[parts(c,np.exp(x)) for x in xs]
    for c1 in (0.,2e-7):
        for k in (.01,.03,.1,.3):
            I=0
            for x,(W0,DW,K,H,dH) in zip(xs,P):
                f=lambda s:K*(W0+DW(s))-(-3*c2*dH+c1*k*k)
                if k>3*H and f(0)>0: s=brentq(f,1e-6,50) if f(50)<0 and f(1e-6)>0 else 0; I+=s*k/H*(xs[0]-xs[1])
            out.append(f'{I:.3g}')
    print(f'  c2={c2:g}: c1=0, k=.01,.03,.1,.3: {out[:4]};  c1=2e-7: {out[4:]}',flush=True)
