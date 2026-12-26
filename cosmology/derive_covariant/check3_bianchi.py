"""Check 3. (A) stress conservation / Bianchi identity in Fourier space, both gauges, with relic sources and finite c14. M=1.
(B) gauge map synchronous -> Newtonian of every equation, including the relic hierarchy and khronon equation. (C) limits."""
import sympy as sp
t,k,c2,c14=sp.symbols('t k c2 c14'); f=lambda n: sp.Function(n)(t); D=sp.diff
a=f('a'); H=D(a,t)/a; hd=D(H/a,t)/a; C=1+sp.Rational(3,2)*c2
rho=3*C*H**2/a**2; P=-C*(2*hd+3*H**2/a**2)                   # total matter+radiation+relics+Lambda
thu,W,S1,dr,dp,Pi=map(f,'thu W S1 dr dp Pi'.split())         # dr,dp: total non-aether; Pi=(rho+P)sigma ; S1=4pi int p^2 G f0 Psi1
M=f('M')                                                     # M=sum (rho+P)theta, relics: canonical momentum density
def ae(dKa,acc,psi):                                         # dKa=a*dK ; aether drho,(rho+P)theta,dP
    dK=dKa/a; return -3*c2*H/a*dK+c14/a**2*acc, c2*k**2/a**2*dKa, c2*(D(dK,t)/a-3*hd*psi+3*H/a*dK)
rhoa=-sp.Rational(9,2)*c2*H**2/a**2; Pa=c2*(3*hd+sp.Rational(9,2)*H**2/a**2)
chk=lambda n,e: print(f'  {n}: residual = {sp.simplify(sp.expand(e))}')
print('(A) synchronous')
h=f('h'); dKa=thu+D(h,t)/2; acc=D(thu,t)+H*thu
kh=c14*(D(acc,t)+H*acc)-(c2*(-k**2*dKa+3*a**2*hd*thu)+a**2*(W*thu-k*S1))   # khronon eq = 0
r,q,p=ae(dKa,acc,0)
# matter side: drho'+3H(drho+dP)+(rho+P)h'/2+M = kS1 - W thu ;  M'+4HM = k^2(dP-Pi)
chk('energy: aether + relic exchange, on khronon eq',D(r,t)+3*H*(r+p)+(rhoa+Pa)*D(h,t)/2+q+(k*S1-W*thu)-kh/a**2)
chk('momentum: aether part conserved identically',D(q,t)+4*H*q-k**2*p)
print('(A) newtonian')
phi,psi=f('phi'),f('psi'); dKa=thu-3*D(phi,t)-3*H*psi; acc=D(thu,t)+H*thu-k**2*psi
kh=c14*(D(acc,t)+H*acc)-(c2*(-k**2*dKa+3*a**2*hd*thu)+a**2*(W*thu-k*S1))
r,q,p=ae(dKa,acc,psi)
chk('energy',D(r,t)+3*H*(r+p)-3*(rhoa+Pa)*D(phi,t)+q+(k*S1-W*thu)-kh/a**2)
chk('momentum',D(q,t)+4*H*q-k**2*p-k**2*(rhoa+Pa)*psi)
print('(A2) Einstein: eq 00 and 0i propagate given trace+traceless and total conservation (synchronous)')
et,M_,dr_,dp_,Pi_=map(f,'et Mt drt dpt Pit'.split())
E00=k**2*et-H*D(h,t)/2+a**2/2*dr_; E0i=k**2*D(et,t)-a**2/2*M_; Etr=D(h,t,2)+2*H*D(h,t)-2*k**2*et+3*a**2*dp_; Esl=D(h,t,2)+6*D(et,t,2)+2*H*(D(h,t)+6*D(et,t))-2*k**2*et+3*a**2*Pi_
rT=rho+rhoa; PT=P+Pa
cons1=D(dr_,t)+3*H*(dr_+dp_)+(rT+PT)*D(h,t)/2+M_; cons2=D(M_,t)+4*H*M_-k**2*(dp_-Pi_)
chk("E00' ",D(E00,t)-( E0i-H*Etr/2 -H*E00 + a**2/2*cons1) )
chk("E0i' ",D(E0i,t)+2*H*E0i-(k**2/6*(Esl-Etr)-a**2/2*cons2))
print('(B) gauge map, alpha=(h\'+6eta\')/2k^2: phi=eta-H al, psi=al\'+H al, th_N=th_S+k^2 al, scalars s_N=s_S-sbar\' al, Psi_N=Psi_S-(dlnf0/dlnq)(H al - i k mu al a e/q)')
eta=f('eta'); al=(D(h,t)+6*D(eta,t))/(2*k**2); ph=eta-H*al; ps=D(al,t)+H*al; tN=thu+k**2*al
KS=(thu+D(h,t)/2)/a; KN=(tN-3*D(ph,t)-3*H*ps)/a; chk('dK_N = dK_S + al*(3H_ph)\'',KN-(KS+al*3*a*hd))
chk('acceleration invariant',D(tN,t)+H*tN-k**2*ps-(D(thu,t)+H*thu))
chk('khronon rhs D_iK invariant',(-k**2*KN*a+3*a**2*hd*tN)-(-k**2*KS*a+3*a**2*hd*thu))
mu,dl=sp.symbols('mu dl'); e,q_=sp.Function('e'),sp.Symbol('q',positive=True); y=sp.Symbol('y',positive=True)
e0=e(q_/a); e1=D(e(y),y).subs(y,q_/a); Gp=(q_/a-e0*e1)*a/q_; PS=f('PS')
s1,s2=sp.symbols('s1 s2'); PN=PS+dl*(s1*H*al+s2*sp.I*k*mu*al*a*e0/q_)
opS=D(PS,t)+sp.I*k*mu*e1*PS+dl*(D(eta,t)-(D(h,t)+6*D(eta,t))/2*mu**2-Gp*mu**2*thu)
opN=D(PN,t)+sp.I*k*mu*e1*PN+dl*(D(ph,t)-sp.I*a*e0/q_*k*mu*ps-Gp*mu**2*tN)
r=sp.expand((opN-opS).doit()); 
for v1 in (1,-1):
    for v2 in (1,-1):
        z=sp.simplify(r.subs({s1:v1,s2:v2}))
        if z==0: print(f'  relic Boltzmann eq: residual = 0 with Psi_N=Psi_S+dlnf0/dlnq*({v1:+d} H al {v2:+d} i k mu al a e/q)')
print('(C) spin-0 speed^2 with gravity (sub-horizon, no matter): ',sp.factor(sp.simplify(c2/(1+sp.Rational(3,2)*c2)*(1-c14/2)/c14)),' ; literature c123(2-c14)/(c14(1-c13)(2+c13+3c2)) at c13=0: c2(2-c14)/(c14(2+3c2))')
