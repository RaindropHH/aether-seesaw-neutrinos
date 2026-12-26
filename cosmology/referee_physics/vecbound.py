"""Own evaluation of the scalar (khronon, k->0) and vector (sub-horizon, relaxed relics) stability bounds.
Own derivation (independent of fit_external): in the frame of the homogeneous background, a relic of canonical momentum q has H1=-(w q).V, w=1-vE/q.
 homogeneous tilt (relics cannot relax):   W0  = -<d^2E/dV^2>       -> integrate by brute force from the EXACT tilted dispersion (no use of the D-formula)
 static wave, k||z, V||x:  v_z d_z df = d_z(H1) df0/dq_z  -> df=(f0'/v) H1 , extra energy  +<w q_x df>  -> W_inf = W0 + (1/3)<(-f0') q^2 w^2 /v>  (particles FOLLOW the potential => less stable)
 bound: 3 c2 (H^2-H') > a^2 W/M^2 ,  H^2-H' = a^2 (rho+P)/(2M^2 g) -> c2/g > (2/3) W/(rho+P)."""
import numpy as np
from numpy.polynomial.laguerre import laggauss
KB=8.617333262e-5; T0=(4/11)**(1/3)*2.7255*KB*(3.044/3)**.25; OG=2.4729793e-5; ONU=OG*7/8*(4/11)**(4/3)*3.044/3
y,wy=laggauss(80); f=1/(np.exp(y)+1); WT=wy*np.exp(y)*f*y**2/(7*np.pi**4/120)
fp=wy*np.exp(y)*(-np.exp(y)/(np.exp(y)+1)**2)*y**2/(7*np.pi**4/120)     # f0'
def disp(p,m,d):
    R=np.sqrt((d*p/2)**2+m*m); s=m*m/(R+d*p/2); return p-s, 1+d*s/(2*R)
def tilt_energy(p,m,d,V,mu):
    """exact E(p,V): aether frame energy om=e(q), om=E sqrt(1+V^2)-V p mu, q^2=om^2-E^2+p^2. Newton on E"""
    g=np.sqrt(1+V*V); E=disp(p,m,d)[0]*1.
    for _ in range(60):
        om=E*g-V*p*mu; q=np.sqrt(om*om-E*E+p*p); e,v=disp(q,m,d); F=om-e; dF=g-v*(om*g-E)/q; E=E-F/dF
    return E
xmu,wmu=np.polynomial.legendre.leggauss(12)
def d2E(p,m,d,h=2e-3):
    r=0
    for a,b in zip(xmu,wmu): r+=b/2*(tilt_energy(p,m,d,h,a)-2*tilt_energy(p,m,d,0*h,a)+tilt_energy(p,m,d,-h,a))/h**2
    return r
def bounds(wb,wc,mu0sq,delta,zs,mlist=None,brute=False):
    m=np.sqrt(delta/2*(mu0sq+2.509e-3-np.array([0,7.388e-5,2.509e-3]))) if mlist is None else np.array(mlist); o=[]
    for z in zs:
        a=1/(1+z); rho=0;P=0;W0=0;Wi=0
        for mi in m/T0:
            p=y/a; e,v=disp(p,mi,delta); w=1-v*e/p; pre=ONU/a**4*a     # energies in units T0 : a*E comoving
            rho+=ONU*(WT*a*e).sum()/a**4; P+=ONU*(WT*y*v).sum()/3/a**4
            if brute: dd=-(WT*a*d2E(p,mi,delta)).sum()
            else: dd=-(fp*y*a*e*w).sum()/3
            W0+=ONU*dd/a**4; Wi+=ONU*(-(fp*y*y*w*w/v)).sum()/3/a**4
        tot=(wb+wc)/a**3+4/3*OG/a**4+rho+P; o.append((2/3*W0/tot,2/3*(W0+Wi)/tot))
    o=np.array(o); c=lambda x:x/(1-1.5*x)
    i,j=o[:,0].argmax(),o[:,1].argmax(); return c(o[i,0]),zs[i],c(o[j,1]),zs[j],o
if __name__=='__main__':
    zs=np.r_[np.linspace(-.9,0,10),np.geomspace(1e-2,3000,500)]
    zp=zs[zs>=0]
    print('brute-force <d2E/dV2> vs formula, B, z=266, 50, 0:'); 
    for z in (266.,50.,0.): print(z,bounds(.0222602,.1181326,.1,.01,[z],brute=True)[0],bounds(.0222602,.1181326,.1,.01,[z])[0])
    for n,mu in (('B',.1),('A',0.)):
        r=bounds(.0222602,.1181326,mu,.01,zp); q=bounds(.0222602,.1181326,mu,.01,zs); print(n,'scalar %.4e at z=%.0f ; vector %.4e at z=%.2f ; vector including future z>-0.9: %.4e at z=%.2f ; ratio %.3f'%(*r[:4],q[2],q[3],r[2]/r[0]))
    print('mu0sq  c2_scalar  c2_vector  x_vector'); 
    for mu in (0,.003,.01,.03,.05,.08,.1,.15,.2,.4): r=bounds(.0222602,.1181326,mu,.01,zp); print('%.3f %.4e %.4e %.4f'%(mu,r[0],r[2],r[2]/r[0]-1))
    print('fixed m\'(B)=22.6 meV-like: vary delta with delta*(mu0sq+..)=const'); 
    for d in (.059,.03,.01,3e-3,1e-3,1e-4,1e-5): mu=.1*.01/d; r=bounds(.0222602,.1181326,mu,d,zp); print('delta %.0e mu0sq %.4g  c2_scalar %.4e (z=%.0f) c2_vector %.4e'%(d,mu,r[0],r[1],r[2]))
    print('mu0sq=.1 fixed, vary delta'); 
    for d in (.059,.03,.01,3e-3,1e-3,1e-4,1e-5): r=bounds(.0222602,.1181326,.1,d,zp); print('delta %.0e m\'=%.2f meV c2_scalar %.4e (z=%.0f) c2_vector %.4e'%(d,1e3*np.sqrt(d/2*.1),r[0],r[1],r[2]))
    # closed form at late times: W_inf -> n m' per species
    n=ONU*WT@(1/ np.ones_like(y)*1.); print('analytic late-time vector bound (2/3) n sum m\'/rho_m :',2/3*ONU*(WT.sum())*np.sqrt(.005*(.1+2.509e-3-np.array([0,7.388e-5,2.509e-3]))).sum()/T0/(.0222602+.1181326))
