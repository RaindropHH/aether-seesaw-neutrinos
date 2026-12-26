"""Same as c13_o4.py but in the time-dependent (L,T) orthonormal basis, where no vertex grows with s_L. weight 1/(1+y^2) = matter-type cut-off."""
import numpy as np
from scipy.integrate import quad
LL,LT,TT=2/15,1/5,7/15
def kin(l,t,o4):
    G=lambda w,E:1/(w*w+E*E); h=.02
    def pp(w,E): # Om^2 coefficient of G(w+Om/2)G(w-Om/2)
        d=(w*w+E*E); # exact: denominator=(w^2-O^2/4)^2+E^2(2w^2+O^2/2)+E^4 -> d^2+O^2(E^2-w^2)/2
        return -(E*E-w*w)/2/d**4
    def f(w):
        gl,gt=G(w,l),G(w,t)
        r=.5*(LL*gl+4*LT*gt+TT*gt)-.5*4*LT*w*w*gl*gt+LL*l*l*gl**2-LL*t*t*gt**2-LL*l**4*pp(w,l)-2*LL*t**4*pp(w,t)
        return r/((1+w*w) if o4 else 1)
    pts=[0,.3*t,t,3*t,10*t,.3*l,l,3*l,10*l,100*l]; pts=sorted(set(pts)); s=sum(quad(f,a,b,epsabs=1e-13,epsrel=1e-11)[0] for a,b in zip(pts,pts[1:]))+quad(f,pts[-1],np.inf)[0]
    return 8*2*s/(2*np.pi)
for l,t in ((1.,1.),(37.1,1.),(109.7,1.),(37.1,37.1)):
    k=kin(l,t,1); g=-np.log((1+l)/2)/6+2/3*np.log((1+t)/2)
    print('l=%g t=%g: |k| kin %.4f (closed %.4f) | K-cut: grad %.3f kin %.3f k13 %.3f'%(l,t,kin(l,t,0),(12*l*l+7*l*t+3*t*t)/(5*l*t*(l+t)),g,k,g-k))
