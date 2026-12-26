import numpy as np, pickle, sympy as sp
from scipy.integrate import quad as Q
from scipy.optimize import brentq
from integrand import *
M=2.4e18; mH=125.; Yt=1.777/174; mu=125.
c2s,ss=sp.symbols('c2 s',positive=True)
OUT=pickle.load(open('closed.pkl','rb')); F={k:sp.lambdify((c2s,ss),v,'mpmath') for k,v in OUT.items()}
s0=lambda C2,C14: np.sqrt(C2*(2-C14)/(C14*(2+3*C2)))
fv=lambda k,C2,C14: float(F[k](C2,s0(C2,C14)))
def Hx(tag,C2,C14,x): return sum(fv(('H',n,tag),C2,C14)*x**n for n in range(3))
# photon absolute e2 (gauge independent) and universal check
sub={c3:-c1,c4:c14-c1,g0:1,g1:1,be:1}
Wm=-2*inverse(quad(L).subs(sub).subs(q,1)); ge2=sp.factor(sp.cancel(sp.together(I('g','e2',Wm).subs(K2,w**2-1))))
print('photon dim-6 integrand:',ge2)
sub2={**sub,g0:sp.Rational(7,3),g1:sp.Rational(2,5),be:sp.Rational(3,4),c1:sp.Rational(1,5),c2:sp.Rational(1,3),c14:sp.Rational(1,7)}
C_={c1:sp.Rational(1,5),c2:sp.Rational(1,3),c14:sp.Rational(1,7)}
Kq=quad(L).subs(sub).subs(q,1); Kq=quad(L).subs({c3:-c1,c4:c14-c1}).subs({g0:sp.Rational(7,3),g1:sp.Rational(2,5),be:sp.Rational(3,4)}).subs(C_).subs(q,1)
print('  gauge independent:',sp.cancel(sp.together(I('g','e2',-2*inverse(Kq)).subs(K2,w**2-1))-ge2.subs(C_))==0)
# numeric L for photon e2: O(4) (log) integral; GR part averages to zero
gf=sp.lambdify((w,c2,c14),ge2,'numpy')
def Lge2(C2,C14):
    g=lambda t: gf(1j*t,C2,C14).real; S=s0(C2,C14)
    G=lambda t: gf(1j*t,1e-9,1e-9).real
    return 2/np.pi*2*Q(lambda t:g(t)-G(t),0,np.inf,points=None,limit=400,epsabs=1e-16)[0]
# generic ellipsoidal cutoff k4^2+z^2 q^2<Lam^2 on non-GR part: (2/pi) int dt dI/(z^2+t^2)
D=pickle.load(open('integrand_v2.pkl','rb')); 
def dI(s,n):
    f=D[s,'v2'][n]; e,r=sp.symbols('e r',positive=True); f0=sp.limit(sp.cancel(f.subs({c2:e*r,c14:e})),e,0)
    return sp.lambdify((w,c2,c14),sp.factor(sp.cancel(sp.together(f-f0))),'numpy')
dH,df=dI('H',0),dI('f',0)
def ell(f,z,C2,C14): return 2/np.pi*2*Q(lambda u:(f(1j*np.exp(u),C2,C14)).real*np.exp(u)/(z*z+np.exp(2*u)),-25,25,limit=800)[0]
C14=2e-7
print('\nLam^2/(16pi^2M^2):',{f'{L_:.0e}':f'{L_**2/(16*np.pi**2*M**2):.2e}' for L_ in (1e9,1e10,1e11,1e13)})
for nm,C2 in (('A',2.8e-4),('B',2.4e-3),('c2=3e-3',3e-3)):
    S=s0(C2,C14); print(f'\n=== {nm}: c2={C2} c14={C14} s0={S:.2f} speed^2={S*S:.0f}  sqrt(c2c14)={np.sqrt(C2*C14):.2e}')
    AH,Af=fv(('H',0,'A'),C2,C14),fv(('f',0,'A'),C2,C14); BH,Bf=fv(('H',0,'B'),C2,C14),fv(('f',0,'B'),C2,C14)
    print(f' O(4):    A_H={AH:.3e} A_f={Af:.3e} A_H-A_f={AH-Af:.3e}   | xi=1/6: A_H={Hx("A",C2,C14,1/6):.3e}  xi=1: {Hx("A",C2,C14,1):.3e}')
    print(f' spatial: B_H={BH:.3e} B_f={Bf:.3e} B_H-B_f={BH-Bf:.3e}   | xi=1/6: B_H={Hx("B",C2,C14,1/6):.3e}  xi=1: {Hx("B",C2,C14,1):.3e}')
    print(' ellipsoid check z=1:',f'{ell(dH,1,C2,C14):.3e} {ell(df,1,C2,C14):.3e}','; z=s0 (|k|<Lam/s0, E<Lam):',f'{ell(dH,S,C2,C14):.3e} {ell(df,S,C2,C14):.3e}','; z=1/s0:',f'{ell(dH,1/S,C2,C14):.3e} {ell(df,1/S,C2,C14):.3e}')
    Lp=M*C14**.75*C2**-.25; Lw=M*(C14*C2)**.25; print(f' strong coupling: momentum {Lp:.2e} GeV, energy {Lw:.2e} GeV; sqrt(c14)M={np.sqrt(C14)*M:.2e}')
    pref=lambda L_: L_**2/(16*np.pi**2*M**2); kap=lambda L_: 2/3*Yt**2/(16*np.pi**2)*np.log(L_/mu)
    for lab,aH,af in (('O(4)',AH,Af),('spatial',BH,Bf),('paper c2',C2,0)):
        for L_ in (1e9,1e10,1e11,1e13):
            print(f'  {lab:9s} L={L_:.0e}: H-gam {pref(L_)*aH:+.2e}  f-gam {pref(L_)*af:+.2e}  H-f {pref(L_)*(aH-af):+.2e}  c_tautau {kap(L_)*pref(L_)*(aH-af):+.2e}')
        mx=max(abs(aH),abs(af),abs(aH-af)); L20=np.sqrt(1e-20/mx*16*np.pi**2)*M
        Lt=brentq(lambda l: np.log(kap(np.exp(l))*pref(np.exp(l))*abs(aH-af)/1e-29),np.log(1e6),np.log(1e19))
        print(f'  {lab:9s} natural-size scale: |dv|=1e-20 at L={L20:.1e}; c_tautau=1e-29 at L={np.exp(Lt):.1e}')
    for x in (0,1/6,1): 
        Lm=Hx('m2',C2,C14,x); print(f'  robust log Higgs xi={x:.2f}: L_m2={Lm:.3e}  dv_H={Lm*mH**2*np.log(1e11/mH)/(8*np.pi**2*M**2):+.2e}')
    Lf=fv(('f',0,'m2'),C2,C14); print(f'  fermion m2 log L={Lf:.3e} (tau) dv={Lf*1.777**2*np.log(1e11/1.777)/(8*np.pi**2*M**2):+.2e}; (top) {Lf*173.**2*np.log(1e11/173)/(8*np.pi**2*M**2):+.2e}')
    Lg=Lge2(C2,C14); eH,ef=fv(('H',0,'e2'),C2,C14),fv(('f',0,'e2'),C2,C14)
    print(f'  dim-6 logs: photon L_e2={Lg:.3e}, H-gam {eH:.3e}, f-gam {ef:.3e}; dv_f-dv_gam at p=1e6 GeV,Lam=1e11: {ef*1e12*np.log(1e5)/(8*np.pi**2*M**2):+.2e}; photon {Lg*1e12*np.log(1e5)/(8*np.pi**2*M**2):+.2e}')
print('\nGR part under a spatial (Lorentz-violating) cut-off on everything:',{str(k):str(v) for k,v in OUT.items() if k[2]=='Bgr'})
for nm,co in (('f-gam',5/3),('H-f',1/3)): print(nm,'|dv|=1e-20 at L=%.1e'%(np.sqrt(1e-20/co*16*np.pi**2)*M))
kap=lambda L_: 2/3*Yt**2/(16*np.pi**2)*np.log(L_/mu)
print('H-f c_tautau=1e-29 at L=%.1e'%np.exp(brentq(lambda l: np.log(kap(np.exp(l))*np.exp(2*l)/(16*np.pi**2*M**2)/3/1e-29),np.log(1e3),np.log(1e19))))
print('smallest c14 with strong-coupling momentum >= Lam:',{f'{nm},{L_:.0e}':f'{(L_/M*C2**.25)**(4/3):.1e}' for nm,C2 in (("A",2.8e-4),("B",2.4e-3)) for L_ in (1e9,1e10,1e11,1e13)})
