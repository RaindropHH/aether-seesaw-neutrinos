"""Aligned one-loop term nu -> S H -> nu, evaluated independently, keeping the speed s=1+delta of S and m_H inside the loop.
chat(E) = y^2/(8 pi^2) * ell(E),  E_nu = p(1-chat).  Paper: ell = ln(Lambda/125 GeV) = 18.2 at 1e10 GeV, for every E.
Feynman parameters (S cone s, on shell p0=p):  a = x s^2+1-x, D = (1-x)[m^2 + x(1-x) p^2 (s^2-1)/a],
 chat = y^2/16pi^2 int dx (1-x)[a^-3/2 + s a^-5/2] ln(L^2/D).
Check: second-order Hamiltonian perturbation theory (wave-number cut-off), compared through differences that do not depend on the cut-off."""
import numpy as np
from scipy.integrate import quad,solve_ivp
mH=125.
def ell(p,d,L=1e10,m=mH):
    s=1+d
    def f(x): a=x*s*s+1-x; return .5*(1-x)*(a**-1.5+s*a**-2.5)*np.log(L*L/((1-x)*(m*m+x*(1-x)*p*p*(s*s-1)/a)))
    return quad(f,0,1,epsabs=1e-10,limit=400,points=[1e-4,1e-2,.5,.99,.9999])[0]
def ham(p,d,m,L):
    """-(8 pi^2/y^2) dE/p from old-fashioned perturbation theory, S momentum k<L"""
    s=1+d; X,Wg=np.polynomial.legendre.leggauss(400)
    def inner(k):
        q1,q2=abs(p-k),p+k; w1,w2=np.hypot(q1,m),np.hypot(q2,m); g1=w1+s*k-p; g2=w2+s*k-p       # both >0 for d>=0
        t=.5*(np.log(g2/g1)*X+np.log(g2*g1)); w=np.exp(t)-s*k+p; q=w*w-m*m
        A=(((p+k)**2-q)/(4*p*k)*(-1)*Wg).sum()*.5*np.log(g2/g1)                                    # denominator p-sk-w=-(w+sk-p); jacobian cancels
        u=.5*(w2-w1)*X+.5*(w2+w1); B=((u*u-m*m-(p-k)**2)/(4*p*k)/(p+s*k+u)*Wg).sum()*.5*(w2-w1); return A+B
    e=np.unique(np.r_[p*np.geomspace(1e-9,1e-1,17),p*(1-np.geomspace(.9,1e-12,49)),p*(1+np.geomspace(1e-12,1,49)),np.geomspace(2*p,L,41)]); x,wg=np.polynomial.legendre.leggauss(24); tot=0
    for a,b in zip(e[:-1],e[1:]):
        if b<=a: continue
        k=.5*(b-a)*x+.5*(b+a); tot+=.5*(b-a)*(wg*np.array([q*inner(q) for q in k])).sum()
    return -tot/p/p                                                                             # dE=y^2/(8pi^2 p) * tot
# ---- renormalisation group: y runs like a neutrino Yukawa (operator H~^dag L), chat_ab is damped by SU(2)xU(1)
def run(L,d,E):
    k=16*np.pi**2; b=np.array([41/10,-19/6,-7]); mu=1e10*np.exp(-ell(E,d))
    def f(t,y):
        g=y[:3]; yt=y[3]; return np.r_[b*g**3/k, yt*(4.5*yt**2-17/20*g[0]**2-9/4*g[1]**2-8*g[2]**2)/k, (3*yt**2-9/20*g[0]**2-9/4*g[1]**2)/k, 16/3*(.15*g[0]**2+.75*g[1]**2)/k, 0]
    # y[4]=ln(y(mu)/y(173)), y[5]=damping exponent, integral of y^2 e^-damp above mu_eff
    s=solve_ivp(f,(0,np.log(L/173.)),[.4626,.6478,1.1666,.937,0,0,0],dense_output=True,rtol=1e-9).sol
    t=np.linspace(np.log(mu/173.),np.log(L/173.),4001); Y=s(t); I=np.exp(2*Y[4]-Y[5]); return np.trapezoid(I,t),np.exp(Y[4,-1]),np.exp(-Y[5,-1])
if __name__=='__main__':
    print('== check: ell(p,d)-ell(p0,d) from Feynman integral and from Hamiltonian perturbation theory (cut-off 1e9 GeV)')
    for d in (1e-2,1e-3):
        for p in (1e3,1e4,1e5,1e6): print('  delta=%g p=%.0e GeV: Feynman %.4f  Hamiltonian %.4f  (relative to p=100 GeV)'%(d,p,ell(p,d)-ell(100.,d),ham(p,d,mH,1e9)-ham(100.,d,mH,1e9)))
    print('== effective logarithm ell(E) at Lambda=1e10 GeV and the scale mu_eff=Lambda exp(-ell); paper value ln(1e10/125)=%.2f'%np.log(1e10/125))
    Eg=(1e3,1e4,6e4,1e5,3e5,1e6,2e6)
    for d in (1e-7,1e-5,1e-4,1e-3,1e-2,5e-2): print('  delta=%.0e'%d,' '.join('%.0e:%.2f'%(E,ell(E,d)) for E in Eg),' mu_eff(1e5)=%.2e GeV'%(1e10*np.exp(-ell(1e5,d))))
    print('== with running of y and gauge damping, Lambda=1e10, delta=0.01')
    for E in (6e4,1e5,1e6,2e6):
        I,yy,dd=run(1e10,.01,E); print('  E=%.0e: ell=%.2f -> %.2f  ; y(L)/y(mt)=%.3f damping(L->mt)=%.3f'%(E,ell(E,.01),I,yy,dd))
    v=174.; d31=2.509e-3*1e-18; print('== size at 100 TeV, delta=0.01: 2E^2 chat/M^2: paper %.0f, with IR cut-off %.0f, plus running %.0f'%tuple(2*1e5**2*.01*l/(16*np.pi**2*v*v) for l in(np.log(1e10/125),ell(1e5,.01),run(1e10,.01,1e5)[0])))
    print('   chat_31 = %.2e (paper), %.2e, %.2e'%tuple(.01*d31*l/(16*np.pi**2*v*v) for l in(np.log(1e10/125),ell(1e5,.01),run(1e10,.01,1e5)[0])))
