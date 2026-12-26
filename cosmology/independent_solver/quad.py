import numpy as np
from scipy.integrate import quad
ex=7*np.pi**4/120
def lag(n): y,w=np.polynomial.laguerre.laggauss(n); return y,w*np.exp(y)
def leg(n,L): x,w=np.polynomial.legendre.leggauss(n); return L*(x+1)/2,w*L/2
def leg2(n,L,p): x,w=np.polynomial.legendre.leggauss(n); t=(x+1)/2; return L*t**p,w/2*L*p*t**(p-1)
def stiel(n):   # Gauss rule for weight -q^3 f0' (all massless perturbation moments exact), discretised Stieltjes
    x,w=leg(600,60.); W=w*x**3*np.exp(-x)/(1+np.exp(-x))**2; P0=np.zeros_like(x);P1=np.ones_like(x);al=[];be=[];nr0=1
    for i in range(n): nr=(W*P1*P1).sum(); al.append((W*x*P1*P1).sum()/nr); be.append(nr/nr0 if i else W.sum()); P0,P1=P1,(x-al[-1])*P1-(be[-1] if i else 0)*P0; nr0=nr; s=np.sqrt(abs(P1).max()); 
    J=np.diag(al)+np.diag(np.sqrt(be[1:]),1)+np.diag(np.sqrt(be[1:]),-1); v,V=np.linalg.eigh(J); return v,be[0]*V[0]**2/(v**3*np.exp(-v)/(1+np.exp(-v))**2)
def W0(q,w,mu): # mu=a m/T ; delta=.01
    f=1/(np.exp(q)+1);D=-q*(1-f);h=.005*q;R=np.hypot(h,mu);s=mu*mu/(R+h); return -(w*q*q*f*D*(q-s)*s*s*1.005/(R*q)).sum()/3
if __name__=='__main__':
    X=leg(4000,60.)
    for n,r in [(f'lag{n}',lag(n)) for n in (16,24,32)]+[(f'leg{n},{L}',leg(n,L)) for n in (16,20,24,32) for L in (24.,32.)]+[(f'stieltjes{n}',stiel(n)) for n in (8,12,16,20)]:
        q,w=r; f=1/(np.exp(q)+1); D=-q*(1-f); I=lambda g:(w*q*q*f*g).sum()
        print('%-12s rho %.0e  <Dq>/-4 %.0e  consistency %.0e  W0(mu=1e-3,.01,.05,.5,10)'%(n,I(q)/ex-1,I(D*q)/-4/ex-1,I(D*q)/I(q)/-4-1),' '.join('%.0e'%(W0(q,w,m)/W0(*X,m)-1) for m in (1e-3,.01,.05,.5,10)))
