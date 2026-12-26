"""Aether loops with the matter-type cut-off w^2+k^2<L^2 (weight 1/(1+y^2), y=w/k).  Gradient part re-derived; shear part in two field bases.
v1 (referee_calculation/c13_o4*.py, final/common.py k13K) used grad=-(1/6)ln((1+l)/2)+(2/3)ln((1+t)/2).  Here: is that coefficient right?"""
import sys; sys.dont_write_bytecode=True
import numpy as np
from scipy.integrate import quad, dblquad
LL,LT,TT=2/15,1/5,7/15
def grad(l,t=None): return -np.log((1+l)/2)/3+(0 if t is None else 4/3*np.log((1+t)/2))
# --- shear part, basis 1 (time-dependent longitudinal/transverse basis, v1 choice) for the general vector
def kin1(l,t):
    pp=lambda w,E:-(E*E-w*w)/2/(w*w+E*E)**4
    def f(w):
        gl,gt=1/(w*w+l*l),1/(w*w+t*t)
        return (.5*(LL*gl+4*LT*gt+TT*gt)-.5*4*LT*w*w*gl*gt+LL*l*l*gl**2-LL*t*t*gt**2-LL*l**4*pp(w,l)-2*LL*t**4*pp(w,t))/(1+w*w)
    return 16/(2*np.pi)*integ(f,l,t)
def integ(f,l,t=1.):
    P=sorted({0,.3,1,3,.3*t,t,3*t,10*t,.3*l,l,3*l,10*l,100*l}); return sum(quad(f,a,b,epsabs=1e-13,epsrel=1e-10)[0] for a,b in zip(P,P[1:]))+quad(f,P[-1],np.inf)[0]
# --- basis 2: comoving orthonormal basis, vertices with explicit l^2,t^2 (method of referee c13_o4.py)
def kin2(l,t,nth=6,nph=6):
    b=np.diag([1.,-1,0])/np.sqrt(2); x,wt=np.polynomial.legendre.leggauss(nth); C=0; E=[l,t,t]; h=.05
    for z,ww in zip(x,wt):
        for ph in (np.arange(nph)+.5)*np.pi/nph:
            s=np.sqrt(1-z*z); k=np.array([s*np.cos(ph),s*np.sin(ph),z]); A=-2*b; kk=np.outer(k,k)
            V=t*t*((k@A@k)*np.eye(3)+A-A@kk-kk@A)+l*l*(A@kk+kk@A); U=np.linalg.svd(kk)[0]; Ab=U.T@A@U; Vb=U.T@V@U
            g=lambda w,Om:sum((Ab[i,j]*(w*w-Om*Om/4)+Vb[i,j])**2/((w-Om/2)**2+E[i]**2)/((w+Om/2)**2+E[j]**2) for i in range(3) for j in range(3))
            f=lambda w:(4*(g(w,h)-g(w,0.))/h**2-(g(w,2*h)-g(w,0.))/(4*h*h))/3/(1+w*w)
            C+=ww/2/nph*(-.25)*2*integ(f,l,t)/(2*np.pi)
    return 8*C
# --- khronon: only the longitudinal oscillator. basis W=k chi (as basis 1) and basis chi
def khr1(l,o4=1):
    f=lambda w:(.5*LL/(w*w+l*l)+LL*l*l/(w*w+l*l)**2+LL*l**4*(l*l-w*w)/2/(w*w+l*l)**4)/((1+w*w) if o4 else 1); return 16/(2*np.pi)*integ(f,l)
def khr2(l,o4=1):   # S=(1/2)int k^2(chi'^2+l^2 k^2 chi^2): vertex eps*(2 w w' + 4 l^2), eps=d ln k ; contact part w w' G -> Omega dependence kept by subtracting the ultra-local piece
    h=.02
    def g(w,Om): a,b=w-Om/2,w+Om/2; return (2*a*b+4*l*l)**2/(a*a+l*l)/(b*b+l*l)
    f=lambda w:(4*(g(w,h)-g(w,0.))/h**2-(g(w,2*h)-g(w,0.))/(4*h*h))/3/((1+w*w) if o4 else 1)
    return 8*LL*(-.25)*2*integ(f,l)/(2*np.pi)
if __name__=='__main__':
    print('== gradient part on S^3 with weight f((w^2+lam)/L^2), f=exp(-x): coefficient of a R L^2/16pi^2 against ln((1+v)/2)')
    n=np.arange(1,2400.); lam,dg=n*(n+2),(n+1)**2; y,wy=np.polynomial.legendre.leggauss(600); th=(y+1)*np.pi/4; wth=wy*np.pi/4
    def E(L,v):                    # (1/2) int dw/2pi sum deg ln[(w^2+v^2 lam)/(w^2+lam)] f ; w=sqrt(lam) tan(th)
        w=np.sqrt(lam)[:,None]*np.tan(th); J=np.sqrt(lam)[:,None]/np.cos(th)**2
        return (dg[:,None]*np.log((w*w+v*v*lam[:,None])/(w*w+lam[:,None]))*np.exp(-(w*w+lam[:,None])/L**2)*J*wth).sum()*2/(4*np.pi)
    for v in (3.,12.,40.,110.):
        a,b=E(200.,v),E(400.,v); c=(16*a-b)/(16*40000-160000)      # removes L^4;  f=exp(-K^2/L^2): int 2K f dK = L^2
        print('  v=%5.1f: %.4f ; ln((1+v)/2)=%.4f ; ratio %.3f'%(v,c*16*np.pi**2/(1/6*6*2*np.pi**2),np.log((1+v)/2),c*16*np.pi**2/(2*np.pi**2)/np.log((1+v)/2)))
    print('  => Delta(M^2)_grad=-2a ln((1+v)/2) X0 M^2: -(1/3)ln((1+l)/2)+(4/3)ln((1+t)/2). The v1 code had half of this.')
    print('== shear part, check without cut-off weight: khronon basis W %.5f, basis chi %.5f, formula 3/(5l) %.5f (l=3)'%(khr1(3.,0),khr2(3.,0),.2))
    print('== khronon: l | grad | kin basis W, chi | k13'); 
    for nm,c2 in (('A',2.803e-4),('B',2.47e-3)):
        l=np.sqrt(c2*(2-2e-7)/(2e-7*(2+3*c2))); print('  ',nm,'l=%.1f'%l,'%.3f | %.4f %.4f | %.2f %.2f'%(grad(l),khr1(l),khr2(l),grad(l)-khr1(l),grad(l)-khr2(l)))
    print('== general vector: l t | grad | kin basis 1, basis 2 | k13 basis 1, basis 2 | v1 code value')
    for nm,c2,c1s in (('A',2.803e-4,(2e-7,2.9e-5,1e-4,2.803e-4)),('B',2.47e-3,(2e-7,3.5e-4,1e-3,2.47e-3))):
        l=np.sqrt(c2*(2-2e-7)/(2e-7*(2+3*c2)))
        for c1 in c1s:
            t=np.sqrt(c1/2e-7); g,a,b=grad(l,t),kin1(l,t),kin2(l,t); print('  ',nm,'c1=%.2g l=%.1f t=%.1f'%(c1,l,t),'%.3f | %.4f %.4f | %.2f %.2f | %.2f'%(g,a,b,g-a,g-b,g/2-a),flush=True)
