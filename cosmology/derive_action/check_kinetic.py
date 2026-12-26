"""Relic kinetic sector. H=N E(p_ph)-N^i p_i in unitary gauge. p_ph=sqrt(gam^ij p_i p_j). D=dlnf0/dlnq, eps=a E(q/a), v=E'(q/a), w=1-v eps/q."""
import sympy as sp, numpy as np
t,k,mu,q,e=sp.symbols('t k mu q epsilon',real=True); I=sp.I
ok=[]
def test(n,x):
    r=sp.simplify(sp.expand(x)); ok.append(r==0); print(('PASS ' if r==0 else 'FAIL ')+n,'' if r==0 else r,flush=True)
a=sp.Function('a')(t); H=a.diff(t)/a; En=sp.Function('E'); f0=sp.Function('f0')
A,B,C,Es,chi,h,eta=[sp.Function(n)(t) for n in ('A','B','C','Eg','chi','h','eta')]
# --- 1. linearised Vlasov in canonical momentum pc (=conserved in background), plane wave e^{ikx}, mu=khat.n
pc=q; ph=lambda s: s.subs(t,t)
z=sp.Symbol('z'); eps=a*En(q/a); v=sp.diff(En(z),z).subs(z,q/a)
dp=(q/a)*(-C+k**2*mu**2*Es)                       # delta p_ph from gam_ij=a^2[(1+2C)d_ij+2 d_i d_j E]
dHam=a*A*En(q/a)+a*v*dp-I*k*mu*q*B                 # N^i=d_i B
fc=sp.Function('fc')(t)                            # delta f at fixed canonical momentum
fcdot=-I*k*mu*v*fc+I*k*mu*f0(q).diff(q)*dHam       # df/dt+v.grad f - grad H . df0/dp=0
D=q*f0(q).diff(q)/f0(q); Psi=sp.Function('Psi')(t)
# physical magnitude variable q'=a p_ph: |pc|=q'(1+C-k^2mu^2E) => f0 Psi = fc + f0' q (C-k^2 mu^2 E)
sh=f0(q).diff(q)*q*(C-k**2*mu**2*Es)
Pd=((fcdot+sh.diff(t))/f0(q)).subs(fc,f0(q)*Psi-sh)
s=Es.diff(t)-B
test("unitary: Psi'+ik mu v Psi = D[C'-k^2mu^2 s+ik mu (eps/q) A]",Pd+I*k*mu*v*Psi-D*(C.diff(t)-k**2*mu**2*s+I*k*mu*eps/q*A))
# --- 2. to a general gauge with khronon chi, variable Psi_s (momentum projected on that gauge's observers)
A0,B0,C0=[sp.Function(n)(t) for n in ('A0','B0','C0')]; w=1-v*eps/q; Ps=sp.Function('Ps')(t)
src=D*(C.diff(t)-k**2*mu**2*s+I*k*mu*eps/q*A).subs({A:A0-chi.diff(t)-H*chi,B:B0+chi,C:C0-H*chi},simultaneous=True).doit()
shift=D*(eps/q*I*k*mu*chi+H*chi)                   # Psi_s=Psi_u+shift
lhs=(-I*k*mu*v*(Ps-shift)+src+shift.diff(t))
tgt=-I*k*mu*v*Ps+D*(C0.diff(t)-k**2*mu**2*(Es.diff(t)-B0)+I*k*mu*eps/q*A0+k**2*mu**2*chi*w)
test("general gauge: Psi_s'+ik mu v Psi_s = D[C'-k^2mu^2 s+ik mu(eps/q)A + mu^2 theta_u w], theta_u=k^2 chi",lhs-tgt)
sy=(tgt+I*k*mu*v*Ps).subs({A0:0,B0:0,C0:-eta,Es:-(h+6*eta)/(2*k**2)}).doit()
test("synchronous source = -D[eta'-mu^2 (h'+6eta'+2 w theta_u)/2]",sy+D*(eta.diff(t)-mu**2*(h.diff(t)+6*eta.diff(t)+2*w*k**2*chi)/2))
print('passed',sum(ok),'of',len(ok))
# --- 3. closed forms for E_-: v, w ; numeric mp check
import mpmath as mp; mp.mp.dps=60
def forms(p,m,d):
    R=np.sqrt((d*p/2)**2+m*m); et=m*m/(R+d*p/2); return p-et,1+d*et/(2*R),et*et*(1+d/2)/(R*p)
mx=0
for p in (1e-3,.1,1,10,100,1e4,1e6):
    d=mp.mpf('0.01'); F=lambda x:x*(1+d/2)-mp.sqrt((d*x/2)**2+1); E=F(mp.mpf(p)); vv=mp.diff(F,p); ww=1-vv*E/p; r=forms(p,1.,.01)
    mx=max(mx,*[abs(float((x-y)/y)) for x,y in zip(r,(E,vv,ww))])
print('closed forms E, v=1+d*eta/(2R), w=eta^2(1+d/2)/(R p): max rel. error',mx)
# --- 4. homogeneous-tilt mass term: W0=rho+P-Y=-(1/3)<q^3 eps w f0'> against the paper's angle-averaged d^2E/dv^2
import sys; sys.dont_write_bytecode=True
def d2E(p,mp_,d):   # copied formula (paper, rev_tilt.py)
    R=np.sqrt((d*p/2)**2+mp_**2); eta=mp_**2/(d*p/2+R); e1=-d/2+d*d*p/(4*R); e2=d*d/(4*R)-(d*d*p/4)**2/R**3
    return 2*(-eta/2+eta**2/(3*p)-e1*p/3+e1*eta/3-e1*p/2+e1*eta-e1*eta**2/(3*p)+e1**2*p/3-e1**2*eta/3-e2*(p-eta)**2/6)
y,wy=np.polynomial.legendre.leggauss(400); X=20*(1+y)+1e-9; wx=20*wy; f=1/(np.exp(X)+1); fp=-f*(1-f)
T0=1.95*8.617333e-5; m=.0225; d=.01; mm=0
for zz in (0,30,100,261,1100,1e4):
    T=T0*(1+zz); E,vv,ww=forms(X*T,m,d)
    Wp=-np.sum(wx*X**2*f*d2E(X*T,m,d)); Wm=-np.sum(wx*X**3*E*ww*fp)/3; Winf=-np.sum(wx*X**4*T*ww/vv*fp)/3
    Y=-np.sum(wx*X**2*E**2/T*vv*fp)/3; en=np.sum(wx*(X**2*E+X**3*T*vv/3)*f)
    print(f'z={zz:7.0f} W_paper={Wp:+.8e} W_here={Wm:+.8e} rho+P-Y={en-Y:+.8e} W_inf/W0={Winf/Wm:.4f}'); mm=max(mm,abs(Wp/Wm-1))
print('max |W_paper/W_here-1| =',mm,'PASS' if mm<1e-6 else 'FAIL')
