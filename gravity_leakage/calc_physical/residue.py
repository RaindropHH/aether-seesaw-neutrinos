"""On-shell second-order check at FINITE p (p=0.2k, fixed angle): frequency integral on the imaginary axis equals the sum over real
intermediate states, (i) a real spin-0 quantum w=s0 k (forward Compton amplitude), (ii) on-shell matter p+-k.
Only species differences converge (the universal h00^2 seagull piece cancels)."""
from mpmath import mp,mpf,quad,sqrt,pi
import logcheck
from logcheck import amp
mp.dps=40; _d=mp.diff
c14,c2=mpf('.02'),mpf('.1'); s=sqrt(c2*(2-c14)/(c14*(2+3*c2)))
C=lambda w:2*c14*c2/(3*c14*c2*w*w+c14*c2+2*c14*w*w-2*c2)
p,c=mpf('.2'),mpf('.35'); E=p
qp=sqrt(1+2*p*c+p*p); qm=sqrt(1-2*p*c+p*p)
def F(w,A,xi):
    H=mpf(10)**-12/(1+abs(w)**2)
    mp.diff=lambda f,x,n=1:(f(H)-f(-H))/(2*H) if n==1 else (f(H)-2*f(mpf(0))+f(-H))/H**2
    r=C(w)*(amp(A,w,E,p,mpf(0),xi,c)-amp('F',w,E,p,mpf(0),xi,c)); mp.diff=_d; return r
def res(w0,A,xi,r=mpf('1e-2'),N=24): return sum(F(w0+r*mp.expjpi(2*mpf(j)/N),A,xi)*r*mp.expjpi(2*mpf(j)/N) for j in range(N))/N
import sys
A=sys.argv[1]; xi=mpf(sys.argv[2])
f=lambda y:F(1j*y,A,xi).real
def G(a,b,n=16):
    x,w=__import__('numpy').polynomial.legendre.leggauss(n); x=[mpf(float(t)) for t in x]
    return sum(mpf(float(wi))*(b-a)/2*f((a+b)/2+(b-a)/2*xi_) for xi_,wi in zip(x,w))
pts=[0,.5,1,1.5,2.5,4,7,12,20,40,80]; base=2*sum(G(mpf(a),mpf(b)) for a,b in zip(pts[:-1],pts[1:]))
# tail: substitute y=1/u, integrand f/u^2 regular
g=lambda u:f(1/u)/u**2
x,w=__import__('numpy').polynomial.legendre.leggauss(12); tail=2*sum(mpf(float(wi))/160*g(mpf(float(t)+1)/160) for t,wi in zip(x,w))
R=[res(z,A,xi) for z in (s,qp-E,qm+E)]
print(A,'xi',mp.nstr(xi,3),'Euclid',mp.nstr(base+tail,10),' on-shell sum',mp.nstr((-2*pi*sum(R)).real,10),' [spin-0 quantum, matter p+k, matter p-k]=',[mp.nstr((-2*pi*r).real,6) for r in R])
