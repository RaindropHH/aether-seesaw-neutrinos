"""Symbolic derivation/checks (unitary-gauge ADM action).  c=c2, g=1+3c2/2, conformal time t, H=a'/a, signature (-+++).
S=(M^2/2)Int N sqrt(gam)[K_ij K^ij-(1+c2)K^2+R3+c14 a_i a^i] + S_m ;  dS_m/dN=-sqrt(gam) rho, dS_m/dN^i=+sqrt(gam) J_i, dS_m/dgam_ij=N sqrt(gam) S^ij/2"""
import sympy as sp
from sympy.calculus.euler import euler_equations
t,x=sp.symbols('t x'); k,c,c14,M,e=sp.symbols('k c2 c14 M epsilon',positive=True); g=1+3*c/2
ok=[]
def test(name,expr):
    r=sp.simplify(sp.expand(expr)); ok.append(r==0); print(('PASS ' if r==0 else 'FAIL ')+name, '' if r==0 else r,flush=True)
# ---------- 1. exact plane-symmetric reduction: gam=diag(e^{2X},e^{2Y},e^{2Y}), N, N^x=b, all functions of (t,x)
Xf,Yf,Nf,bf=[sp.Function(n)(t,x) for n in ('X','Y','N','b')]
Kx=(Xf.diff(t)-bf*Xf.diff(x)-bf.diff(x))/Nf; Ky=(Yf.diff(t)-bf*Yf.diff(x))/Nf
def ricci3(X,Y):
    q=sp.symbols('x y z'); G=sp.diag(sp.exp(2*X),sp.exp(2*Y),sp.exp(2*Y)); Gi=G.inv()
    Ga=[[[sum(Gi[i,l]*(G[l,j].diff(q[m])+G[l,m].diff(q[j])-G[j,m].diff(q[l])) for l in range(3))/2 for m in range(3)] for j in range(3)] for i in range(3)]
    R=0
    for j in range(3):
        for m in range(3):
            R+=Gi[j,m]*sum(Ga[i][j][m].diff(q[i])-Ga[i][j][i].diff(q[m])+sum(Ga[i][i][l]*Ga[l][j][m]-Ga[i][m][l]*Ga[l][j][i] for l in range(3)) for i in range(3))
    return sp.simplify(R)
R3=ricci3(Xf,Yf); vol=sp.exp(Xf+2*Yf)
L=M**2/2*Nf*vol*(Kx**2+2*Ky**2-(1+c)*(Kx+2*Ky)**2+R3+c14*sp.exp(-2*Xf)*(Nf.diff(x)/Nf)**2)
def EL(f): 
    r=L.diff(f)
    for v in (t,x): r-=sp.diff(L.diff(f.diff(v)),v)
    for v in ((x,x),(t,x),(t,t)): r+=sp.diff(L.diff(f.diff(*v)),*v) if L.has(f.diff(*v)) else 0
    return r
eq={n:EL(f) for n,f in (('N',Nf),('b',bf),('X',Xf),('Y',Yf))}
# matter side: dS/dN=-vol rho ; dS/db=vol J_x ; dS/dX=N vol S^x_x ; dS/dY=2 N vol S^y_y
a=sp.Function('a')(t); H=a.diff(t)/a
A,B,C,E=[sp.Function(n)(t) for n in 'ABCE']; r0,P0=[sp.Function(n)(t) for n in ('rho','P')]
dr,Q,dP,S2=[sp.Function(n)(t) for n in ('drho','Q','dP','Sg')]     # S2=(rho+P)sigma of Ma-Bertschinger; Q=(rho+P)theta = momentum density
co,si=sp.cos(k*x),sp.sin(k*x)
# gam_xx=a^2(1+2C+2 d_x^2 E), N^x=d_x B, N=a(1+A) with X-dependence cos(kx)
sub={Xf:sp.log(a)+e*(C-k**2*E)*co,Yf:sp.log(a)+e*C*co,Nf:a*(1+e*A*co),bf:-e*k*B*si}
def lin(expr):
    r=expr.subs(sub).doit(); z=r.subs(e,0).doit(); o=r.diff(e).subs(e,0).doit(); return sp.simplify(z),sp.simplify(o)
# momentum density: J_i=a(rho+P)v_i, theta=d_i v_i => for v_x=d_x U, theta=-k^2 U cos => J_x = a*(Q/k) sin(kx)
rho=r0+e*dr*co; Jx=e*a*Q/k*si
# MB: (rho+P)sigma=-(khat_i khat_j-1/3)Sigma^i_j => S^x_x=P+dP-S2, S^y_y=P+dP+S2/2
Sx=P0+e*(dP-S2)*co; Sy=P0+e*(dP+S2/2)*co
full={'N':eq['N']-vol*rho,'b':eq['b']+vol*Jx,'X':eq['X']+Nf*vol*Sx,'Y':eq['Y']+2*Nf*vol*Sy}
res={n:lin(v) for n,v in full.items()}
rhob=3*M**2*g*(a.diff(t)/a**2)**2; bg={r0:rhob}
test('background Friedmann 3 M^2 (1+3c2/2) H^2=rho',res['N'][0].subs(bg))
Pb=sp.solve(res['X'][0],P0)[0]; test('background trace: rho+P=-2 M^2 g dH/dt',Pb+rhob+2*M**2*g*(sp.diff(a.diff(t)/a**2,t)/a))
def cl(z): return sp.simplify(z.subs({r0:rhob,P0:Pb}).doit())
s=E.diff(t)-B; th=C.diff(t)-H*A; aK=3*th-k**2*s     # aK = a*deltaK
E00=2*k**2*C+2*g*H*aK+c14*k**2*A-a**2*dr/M**2
E0i=k**2*(-2*g*th+c*k**2*s)-a**2*Q/M**2
Etl=s.diff(t)+2*H*s-C-A-sp.Rational(3,2)*a**2*S2/(M**2*k**2)
def prop(z,E,v): z=sp.expand(z); E=sp.expand(E); return z*E.coeff(v)-E*z.coeff(v)   # zero iff z is E up to a factor
test('00 (unitary)',prop(cl(res['N'][1]/co),E00,dr))
test('0i (unitary)',prop(cl(res['b'][1]/si),E0i,Q))
X1=cl(res['X'][1]/co); Y1=cl(res['Y'][1]/co)
tl=sp.expand(X1-Y1/2); r=sp.expand(Etl)
test('traceless (unitary)  s\'+2H s-C-A=(3/2)a^2(rho+P)sigma/(k^2M^2)',tl*r.coeff(S2)-r*tl.coeff(S2))
# trace
tr=sp.expand(X1+Y1); trn=sp.expand(tr/tr.coeff(dP))
Etr=dP-(-(M**2/a**2)*( (2*g*(aK.diff(t)+2*H*aK) +2*k**2*(C+A)-6*g*(H.diff(t)-H**2)*A)/3 ))
test('trace (unitary) a^2 dP/M^2 = -(1/3)[2g((aK)\'+2H aK)+2k^2(C+A)-6g(H\'-H^2)A]',trn-Etr)
E00f,E0if,Etlf,Etrf=E00,E0i,Etl,Etr
# ---------- 2. go to a general gauge with khronon T=t+chi, then synchronous and Newtonian
chi=sp.Function('chi')(t); h,eta,phi,psi=[sp.Function(n)(t) for n in ('h','eta','phi','psi')]
wen=rhob+Pb  # rho+P
def gauge(expr,Ag,Bg,Cg,Eg):
    # matter: drho_u=drho-rho'chi, dP_u=dP-P'chi, Q_u=Q-(rho+P)k^2 chi
    z=expr.subs({dr:dr-rhob.diff(t)*chi,dP:dP-Pb.diff(t)*chi,Q:Q-wen*k**2*chi},simultaneous=True)
    return z.subs({A:Ag-chi.diff(t)-H*chi,B:Bg+chi,C:Cg-H*chi,E:Eg},simultaneous=True).doit()
syn=(0,0,-eta,-(h+6*eta)/(2*k**2)); thu=k**2*chi
hd=h.diff(t); ed=eta.diff(t)
test('sync 00',gauge(E00f,*syn)-(-2*k**2*eta+g*H*hd+3*c*H*thu-c14*(thu.diff(t)+H*thu)-a**2*dr/M**2))
test('sync 0i',gauge(E0if,*syn)-(2*k**2*ed-c*k**2*(hd/2+thu)-a**2*Q/M**2))
test('sync traceless (GR form, no u)',gauge(Etlf,*syn)*(-2*k**2)-(hd.diff(t)+6*ed.diff(t)+2*H*(hd+6*ed)-2*k**2*eta+3*a**2*S2/M**2))
test('sync trace',gauge(Etrf,*syn)*3*a**2/M**2-(g*(hd.diff(t)+2*H*hd)-2*k**2*eta+3*c*(thu.diff(t)+2*H*thu)+3*a**2*dP/M**2))
new=(psi,0,-phi,0); F=phi.diff(t)+H*psi
test('Newt 00',gauge(E00f,*new)-(-2*k**2*phi-6*g*H*F+3*c*H*thu+c14*(k**2*psi-thu.diff(t)-H*thu)-a**2*dr/M**2))
test('Newt 0i',gauge(E0if,*new)-(k**2*(2*g*F-c*thu)-a**2*Q/M**2))
test('Newt traceless',gauge(Etlf,*new)-(phi-psi-sp.Rational(3,2)*a**2*S2/(M**2*k**2)))
# ---------- 3. Bianchi: with relic continuity  drho'=-3H(drho+dP)-(rho+P)(aK+3HA-...)...-(Q+Rf)  the khronon equation follows
Rf=sp.Function('Rf')(t)   # Rf = (energy flux - momentum density) in aether frame, k-weighted
# unitary gauge matter: continuity & Euler for TOTAL matter (standard part has flux=momentum)
aKg=3*C.diff(t)-k**2*s
cont=-3*H*(dr+dP)-wen*aKg-(Q+Rf); eul=-4*H*Q+k**2*dP-k**2*S2+k**2*wen*A
d00=E00f.diff(t).subs(dr.diff(t),cont)
Kh=k**2*(c*aK-c14*(A.diff(t)+H*A))-a**2*Rf/M**2
trs=Etrf*3*a**2/M**2
comb=d00+H*E00f-H*trs+E0if
test('d(00)/dt+H(00)-H(trace)+(0i) = -(khronon eq.) (unitary)',comb+Kh)
d0i=E0if.diff(t).subs(Q.diff(t),eul)+2*H*E0if
test('d(0i)/dt+2H(0i)+(k^2/3)(trace)+(2k^4/3)(traceless)=0 given Euler',d0i+k**2*trs/3+sp.Rational(2,3)*k**4*Etlf)
Khs=gauge(Kh.subs(Rf,0),*syn); 
test('sync khronon',Khs-(c*(k**2+3*(H**2-H.diff(t)))*thu+c*k**2*hd/2+c14*(thu.diff(t,2)+2*H*thu.diff(t)+(H.diff(t)+H**2)*thu)))
Khn=gauge(Kh.subs(Rf,0),*new)
test('Newt khronon',Khn-(c*(k**2+3*(H**2-H.diff(t)))*thu-3*c*k**2*F+c14*(thu.diff(t,2)+2*H*thu.diff(t)+(H.diff(t)+H**2)*thu-k**2*(psi.diff(t)+H*psi))))
print('passed',sum(ok),'of',len(ok))
