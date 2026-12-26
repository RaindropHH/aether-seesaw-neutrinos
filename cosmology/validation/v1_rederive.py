"""Hand re-derivation, independent route (third derivation), checked symbolically.
UNITARY GAUGE (u = unit normal of the slices). Action (M^2/2) sqrt(h) N [K_ij K^ij - (1+c2) K^2 + R3] + S_matter, relics: H = N E(|p|) - beta^i p_i (no explicit aether force here).
From the synchronous gauge shift tau -> tau+T with T = theta_u/k^2: N=1-(T'+HT), B=T, h_ij -> h_ij - 2HT delta_ij. H = a'/a, r = 3a^2 x (CLASS density units).
(1) Hamiltonian constraint, (2) momentum constraint -> equations.md 00 and 0i.   (3) trace equation from varying the volume at fixed N,beta.
(4) khronon equation = d/dtau(00) with (2),(3) and the relic energy equation, whose aether term comes from H1 = w p.v_u.
(5) moments of the relic Boltzmann equation: energy conservation with -W0 theta_u, momentum conservation.  (6) sign and size of w and W0 from a boosted dispersion relation."""
import sympy as S
k,H,Hp,c2,a,w,D=S.symbols('k H Hp c2 a w D'); eta,etap,hp,hpp,th,thp,dr,dp,Tm,Te,W0,RP=S.symbols('eta etap hp hpp th thp dr dp Tm Te W0 RP')
g=1+S.Rational(3,2)*c2; T=th/k**2; rp=3*H*RP             # rp = -rho'
A3=3*a**2; bg={RP:2*g*(H**2-Hp)/A3}
sh=lambda e:S.simplify(S.expand(e))
E00=g*H*hp+3*c2*H*th-2*k**2*eta-A3*dr; E0i=2*k**2*etap-A3*Tm-c2*k**2*(hp/2+th)
Etr=g*(hpp+2*H*hp)-2*k**2*eta+3*c2*(thp+2*H*th)+3*A3*dp
Ekh=(c2*(k**2+3*(H**2-Hp))-A3*W0)*th+c2*k**2*hp/2-A3*(Te-Tm)
# (1) g H (a dK) = k^2 (eta+HT) + (1/2) A3 (dr - rho' T);  a dK = h'/2 + 3(H^2-H')T + k^2 T
aK=hp/2+3*(H**2-Hp)*T+k**2*T
print('1 Hamiltonian constraint - 00 :',sh((2*(g*H*aK-k**2*(eta+H*T)-A3/2*(dr+rp*T))-E00).subs(bg)))
# (2) d_j K_ij - (1+c2) d_i K = momentum density relative to the slices, Tm -> Tm - RP theta_u
print('2 momentum constraint - 0i    :',sh((2*etap*k**2-2*(H**2-Hp)*th-c2*k**2*aK-A3*(Tm-RP*th)-E0i).subs(bg)))
# (3) GR trace + c2 part 3 c2 [3 H Z + a(Z/a)'],  Z = a dK in the frame of u = h'/2+theta_u
Z,Zp=hp/2+th,hpp/2+thp
print('3 trace equation              :',sh(hpp+2*H*hp-2*k**2*eta+3*A3*dp+3*c2*(3*H*Z+Zp-H*Z)-Etr))
# (4)
drp=-3*H*(dr+dp)-RP*hp/2-Te-W0*th
dE=g*(Hp*hp+H*hpp)+3*c2*(Hp*th+H*thp)-2*k**2*etap-A3*(2*H*dr+drp)
s=dE.subs(hpp,S.solve(Etr,hpp)[0]).subs(etap,S.solve(E0i,etap)[0]).subs(eta,S.solve(E00,eta)[0]).subs(bg)
print('4 d(00)/dtau + khronon        :',sh(s+Ekh))
# (5) per momentum: E(p), eps=aE(q/a), v; <D X> = -<X' q + 3X>, a generic function
q,m,d,x,mu,V=S.symbols('q m d x mu V',positive=True); f=S.Function('f')(q)
R=S.sqrt((d*q/2)**2+a**2*m**2); eps=q+d*q/2-R; v=S.diff(eps,q); ww=1-v*eps/q
print('5a d eps/dlna = eps - q v     :',S.simplify(a*S.diff(eps,a)-(eps-q*v)))
print('5b (q^3 eps)\'/q^2 = 3 eps+q v  (gives -(rho+P)h\'/2):',S.simplify(S.diff(q**3*eps,q)/q**2-3*eps-q*v))
print('5c code form of w             :',S.simplify(ww-(q-eps)**2*(1+d/2)/(R*q)))
# (6) aether moving with velocity V along z: omega=e(|p'|), Lorentz: p=(E,p) -> omega = G(E - V p mu), p'^2 = omega^2 - E^2 + p^2.  expand E(p,V)
e=S.Function('e'); E1,E2,P=S.symbols('E1 E2 p',positive=True); En=e(P)+E1*V+E2*V**2; G=1+V**2/2
om=S.expand(S.series(S.expand(G*(En-V*P*mu)),V,0,3).removeO()); p2=om**2-En**2+P**2
y=S.symbols('y'); dq=S.series(S.sqrt(p2),V,0,3).removeO(); dq=S.expand(dq); d1,d2=dq.coeff(V,1),dq.coeff(V,2)
ep,epp=S.symbols('ep epp'); e0=S.symbols('e0'); r=lambda z:z.subs(e(P),e0)
eq1=r(om.coeff(V,1))-ep*r(d1); s1=S.solve(eq1,E1)[0]
eq2=r(om.coeff(V,2))-ep*r(d2)-epp*r(d1)**2/2; s2=S.solve(eq2,E2)[0].subs(E1,s1)
print('6a E1 = w p mu, w=1-vE/p      :',S.simplify(s1-(1-ep*e0/P)*P*mu))
avg=S.simplify(S.integrate(S.expand(2*s2),(mu,-1,1))/2)
# W0 = -(1/3)<D eps w> = + (1/3)<(q^3 eps w)'/q^2>;  paper: W = -<d2E/dV2>
F=P**3*e(P)*(1-S.diff(e(P),P)*e(P)/P); Wk=S.diff(F,P)/P**2/3
Wk=Wk.doit().subs(S.diff(e(P),P,2),epp).subs(S.diff(e(P),P),ep).subs(e(P),e0)
print('6b W0 + <d2E/dV2>             :',S.simplify(Wk+avg))
