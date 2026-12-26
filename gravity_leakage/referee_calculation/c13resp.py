"""Referee: kinetic (shear) term of aether loops by Euclidean linear response in comoving variables w_i, gamma=exp(2b(t)); all frequencies. Compare kin(l,t) of aether_c13.py."""
import numpy as np
from scipy.integrate import quad
b=np.diag([1.,-1,0])/np.sqrt(2)
def kin(l,t,nth=8,nph=8):
    x,wt=np.polynomial.legendre.leggauss(nth); C=0
    def Om2(V0,k,E):   # -1/4 * d/dOm^2 of int dw/2pi tr G V G' V
        A=-2*b; U=np.linalg.svd(np.outer(k,k))[0]; Ab=U.T@A@U; Vb=U.T@V0@U
        h=.05; r=[]
        def I(Om): 
            f=lambda w: sum((Ab[i,j]*(w-Om/2)*(w+Om/2)+Vb[i,j])**2/((w-Om/2)**2+E[i]**2)/((w+Om/2)**2+E[j]**2)-Ab[i,j]**2 for i in range(3) for j in range(3))
            return 2*quad(f,0,np.inf,epsabs=1e-12,epsrel=1e-12,limit=400)[0]/(2*np.pi)
        I0=I(0.); a=(I(h)-I0)/h**2; c=(I(2*h)-I0)/(4*h*h); return -.25*(4*a-c)/3
    for z,ww in zip(x,wt):
        for ph in (np.arange(nph)+.5)*np.pi/nph/1:
            s=np.sqrt(1-z*z); k=np.array([s*np.cos(ph),s*np.sin(ph),z]); G=-2*b; I=np.eye(3); kk=np.outer(k,k)
            V=t*t*((k@G@k)*I+G-G@kk-kk@G)+l*l*(G@kk+kk@G)
            C+=ww/2/nph*Om2(V,k,[l,t,t])
    return 8*C
th=lambda l,t:(12*l*l+7*l*t+3*t*t)/(5*l*t*(l+t))
for l,t in ((1.,1.),(2.,1.),(5.,1.),(1.,3.)): print(l,t,'response %.5f  authors %.5f'%(kin(l,t),th(l,t)),flush=True)
