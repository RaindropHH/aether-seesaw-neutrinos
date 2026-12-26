"""Check 2. Relic sector from the exact constraint w=e(q), w=-u.p, q^2=p^2+(u.p)^2.
(i) Liouville equation in both gauges, symbolically, for arbitrary e(p). (ii) moments = metric/aether variations of -int f H.
(iii) W against the paper's closed form and against direct root finding."""
import sympy as sp, numpy as np, os, sys
t,x,ep,px,pp,k=sp.symbols('t x ep px pp k',real=True); e=sp.Function('e'); f0=sp.Function('f0'); a=sp.Function('a')(t)
F=lambda n: sp.Function(n)(t,x); V=F('V')
print('(i) Liouville residuals (0 expected)')
def boltz(N,A,B,claim):
    # H=a N eps, eps=e(phat)+V G n  (first order solution of cosh X eps - sinh X phat_x = e(q), verified numerically in iii)
    r=sp.sqrt(px**2+pp**2); n=px/r
    Hx=lambda px_,pp_: None
    ph=r*(1-ep*(n**2*A+(1-n**2)*B))/a                      # |phat| to first order
    y=sp.Symbol('y',positive=True); e0,e1=e(r/a),sp.diff(e(y),y).subs(y,r/a)
    Hc=a*(1+ep*N)*(e0+e1*(ph-r/a))+ep*a*V*n*(r/a-e0*e1)
    Psi=sp.Function('Psi')(t,x,px,pp)
    q=r*(1-ep*(n**2*A+(1-n**2)*B)); fr=f0(r); f=fr+sp.diff(f0(y),y).subs(y,r)*(q-r)+ep*fr*Psi
    D=sp.diff(f,t)+sp.diff(Hc,px)*sp.diff(f,x)-sp.diff(Hc,x)*sp.diff(f,px)
    z=sp.simplify(D.subs(ep,0).doit()); o=sp.diff(D,ep).subs(ep,0).doit()
    Q,m=sp.symbols('Q m',positive=True)
    dl=sp.diff(f0(y),y).subs(y,r)*r/fr; P=r/a; Gp=(P-e0*e1)/P
    c=fr*(sp.diff(Psi,t)+n*e1*sp.diff(Psi,x)+dl*claim(n,e0/P,Gp))
    return z,sp.simplify(sp.expand((o-c).doit()))
h,eta,phi,psi=map(F,('h','eta','phi','psi'))
print('  synchronous:',boltz(0,(h+4*eta)/2,-eta,lambda n,eq,Gp: sp.diff(eta,t)-(sp.diff(h,t)+6*sp.diff(eta,t))/2*n**2-Gp*n**2*sp.diff(V,x)))
print('  newtonian  :',boltz(psi,-phi,-phi,lambda n,eq,Gp: sp.diff(phi,t)-eq*n*sp.diff(psi,x)-Gp*n**2*sp.diff(V,x)))
print('(ii,iii) numbers, m\'=1, delta=0.01')
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../code'))
from scipy.optimize import brentq
import mpmath as mp; mp.mp.dps=40
d=mp.mpf('0.01'); en=lambda p: p-1/(d*p/2+mp.sqrt((d*p/2)**2+1)); de=lambda p: 1+d/2-d*d*p/4/mp.sqrt((d*p/2)**2+1)
def eps(p,mu,X):                                           # exact normal-frame energy
    fn=lambda E: (lambda w: w-en(mp.sqrt(p*p-E*E+w*w)))(E*mp.cosh(X)-mp.sinh(X)*p*mu)
    return mp.findroot(fn,en(p)+X*(p-en(p)*de(p))*mu)
h_=mp.mpf('1e-8')
for p,mu in ((.7,.3),(3,-.6),(40,.9),(300,.5)):
    p=mp.mpf(p); mu=mp.mpf(mu); num=(eps(p,mu,h_)-eps(p,mu,-h_))/(2*h_); print(f'  p={float(p):5g} mu={float(mu):4g}: dE/dX exact {float(num):+.10f}  G(p)mu {float((p-en(p)*de(p))*mu):+.10f}')
# W: three ways, FD distribution with T/m'
x_,w_=np.polynomial.legendre.leggauss(8)
def d2E(p):
    d_=.01; R=np.sqrt((d_*p/2)**2+1); et=1/(d_*p/2+R); e1=-d_/2+d_*d_*p/(4*R); e2=d_*d_/(4*R)-(d_*d_*p/4)**2/R**3
    return 2*(-et/2+et**2/(3*p)-e1*p/3+e1*et/3-e1*p/2+e1*et-e1*et**2/(3*p)+e1**2*p/3-e1**2*et/3-e2*(p-et)**2/6)
for T in (.3,3.,30.,300.):
    g,wg=np.polynomial.legendre.leggauss(400); X=20*(g+1)+1e-9; wx=20*wg; p=X*T; f=1/(np.exp(X)+1); fp=-f*(1-f)/T
    e_=np.array([float(en(mp.mpf(v))) for v in p]); G=np.array([float(mp.mpf(v)-en(mp.mpf(v))*de(mp.mpf(v))) for v in p])
    W1=-(4*np.pi/3)*np.sum(wx*T*p**2*G*e_*fp); W2=-4*np.pi*np.sum(wx*T*p**2*f*d2E(p))
    P=np.sum(wx*T*4*np.pi*p**2*f*np.array([float(de(mp.mpf(v))) for v in p])*p)/3; rho=np.sum(wx*T*4*np.pi*p**2*f*e_); enth=-(4*np.pi/3)*np.sum(wx*T*p**3*e_*fp)
    print(f'  T/m\'={T:5g}: W new formula {W1:+.8e}  paper closed form {W2:+.8e}   rho+P {rho+P:+.8e}  -(1/3)int p^3 e f0\' {enth:+.8e}')
