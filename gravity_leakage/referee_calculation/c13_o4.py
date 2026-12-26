"""Referee: aether-loop c13 with the SAME cut-off as the matter loops, w^2+k^2<L^2 (loop frequency symmetric w+-Om/2; the measure constant is fixed so that a mode of speed 1 gives no gradient term)."""
import numpy as np
from scipy.integrate import quad
b=np.diag([1.,-1,0])/np.sqrt(2)
def kin(l,t,o4,nth=6,nph=6):
    x,wt=np.polynomial.legendre.leggauss(nth); C=0; E=[l,t,t]; h=.05
    for z,ww in zip(x,wt):
        for ph in (np.arange(nph)+.5)*np.pi/nph:
            s=np.sqrt(1-z*z); k=np.array([s*np.cos(ph),s*np.sin(ph),z]); A=-2*b; kk=np.outer(k,k)
            V=t*t*((k@A@k)*np.eye(3)+A-A@kk-kk@A)+l*l*(A@kk+kk@A); U=np.linalg.svd(kk)[0]; Ab=U.T@A@U; Vb=U.T@V@U
            def g(w,Om): return sum((Ab[i,j]*(w*w-Om*Om/4)+Vb[i,j])**2/((w-Om/2)**2+E[i]**2)/((w+Om/2)**2+E[j]**2) for i in range(3) for j in range(3))
            def f(w): # symmetric in Om for the sum over i,j ; Om^2 coefficient, 4th order
                g0=g(w,0.); a=(g(w,h)-g0)/h**2; c=(g(w,2*h)-g0)/(4*h*h); return (4*a-c)/3/((1+w*w) if o4 else 1)
            C+=ww/2/nph*(-.25)*2*quad(f,0,np.inf,epsabs=1e-10,epsrel=1e-9,limit=400,)[0]/(2*np.pi)
    return 8*C
for l,t in ((1.,1.),(37.1,1.),(109.7,1.),(37.1,37.1)):
    print('l=%g t=%g'%(l,t),'kin |k|: %.4f (closed %.4f)'%(kin(l,t,0),(12*l*l+7*l*t+3*t*t)/(5*l*t*(l+t))),end=' ')
    k=kin(l,t,1); g=-np.log((1+l)/2)/6+2/3*np.log((1+t)/2); print(' O4: grad %.3f kin %.3f k13 %.3f  | authors energy cut-off %.3f'%(g,k,g-k,-(20*l**4*t**2+36*l**4+15*l**3*t**3+36*l**3*t-5*l**2*t**4-24*l**2*t**2+21*l*t**3+21*t**4)/(30*l**3*t**3*(l+t))),flush=True)
