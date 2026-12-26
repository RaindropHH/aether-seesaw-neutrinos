"""Symbolic check of the transverse (vector) quadratic action and of the relic Hamiltonian. signature (+---).
Metric (ADM, gauge F_i=0): ds^2=a^2 dt^2 - a^2 (dx - B dt)^2, B=B(t,z) along x (transverse). u_x = a V(t,z), u_0 from u^2=1.
Checks: (1) sqrt(-g) theta^2, F_ab F^ab, a_a a^a to 2nd order; (2) sqrt(-g) R (GR part); (3) relic H(q;V,B) to 2nd order -> H=q.B - w q.V + ..., <d2H/dV2>, W0."""
import sympy as sp, itertools
t,x,y,z,e,k,M=sp.symbols('t x y z e k M',real=True); a=sp.Function('a',positive=True)(t); V=sp.Function('V')(t,z); B=sp.Function('B')(t,z); X=[t,x,y,z]
b=e*B; v=e*V
g=sp.Matrix([[a**2*(1-b**2),a**2*b,0,0],[a**2*b,-a**2,0,0],[0,0,-a**2,0],[0,0,0,-a**2]]); gi=sp.simplify(g.inv()); sq=a**4
ser=lambda f:sp.expand(sp.series(f,e,0,3).removeO())
u0=sp.Symbol('u0'); sol=[s for s in sp.solve(gi[0,0]*u0**2+2*gi[0,1]*u0*a*v+gi[1,1]*a**2*v**2-1,u0)]
s0=[s for s in sol if sp.simplify(s.subs(e,0)/a)==1][0]; ul=[ser(s0),a*v,0,0]; uu=[ser(sum(gi[i,j]*ul[j] for j in range(4))) for i in range(4)]
th=ser(sum(sp.diff(sq*uu[i],X[i]) for i in range(4))/sq)
c=lambda f,n:sp.simplify(sp.expand(f).coeff(e,n))
H=sp.diff(a,t)/a
L2=c(ser(sq*th**2),2)                                         # to compare with 3a^2(H^2-H')V^2 up to total derivative
tot=sp.simplify(L2-3*a**2*(H**2-sp.diff(H,t))*V**2-sp.diff(3*H*a**2*V**2,t)); print('c2: a^4 theta^2|_2 - 3a^2(H^2-H\')V^2 - d/dt(3 H a^2 V^2) =',tot,'(no B)')
F=sp.Matrix(4,4,lambda i,j:sp.diff(ul[j],X[i])-sp.diff(ul[i],X[j]))
FF=c(ser(sq*sum(gi[i,m]*gi[j,n]*F[i,j]*F[m,n] for i,j,m,n in itertools.product(range(4),repeat=4) if gi[i,m]!=0 and gi[j,n]!=0)),2)
print("c1: a^4 F^2|_2 + 2 (aV)'^2 - 2 a^2 (dzV)^2 =",sp.simplify(FF+2*sp.diff(a*V,t)**2-2*a**2*sp.diff(V,z)**2))
A=[ser(sum(uu[m]*F[m,i] for m in range(4))) for i in range(4)]
AA=c(ser(sq*sum(gi[i,j]*A[i]*A[j] for i in range(4) for j in range(4))),2); print("c4: a^4 a_i a^i|_2 + (aV)'^2 =",sp.simplify(AA+sp.diff(a*V,t)**2))
G=[[[sum(gi[i,l]*(sp.diff(g[l,j],X[m])+sp.diff(g[l,m],X[j])-sp.diff(g[j,m],X[l])) for l in range(4))/2 for m in range(4)] for j in range(4)] for i in range(4)]
Ric=lambda j,m:sum(sp.diff(G[i][j][m],X[i])-sp.diff(G[i][j][i],X[m])+sum(G[i][i][l]*G[l][j][m]-G[i][m][l]*G[l][j][i] for l in range(4)) for i in range(4))
R=sum(gi[j,m]*Ric(j,m) for j in range(4) for m in range(4) if gi[j,m]!=0)
R2=c(ser(sp.expand(sq*R)),2); 
# Euler-Lagrange of R2 with respect to B compared with that of  -(1/2) a^2 (dzB)^2 (so that -(M^2/2) sqrt(-g) R -> (M^2/4) a^2 (dzB)^2 , + sign fixed by gravitons)
def EL(L,f):
    r=sp.diff(L,f)
    for s in (t,z): r-=sp.diff(sp.diff(L,sp.diff(f,s)),s)
    for s1,s2 in ((t,t),(z,z),(t,z)): r+=sp.diff(sp.diff(L,sp.diff(f,s1,s2)),s1,s2)
    return sp.simplify(r)
E1=EL(R2,B); ratio=sp.simplify(E1/(a**2*sp.diff(B,z,2))); print('GR: EL_B[sqrt(-g)R]/(a^2 B_zz) =',ratio)
print("  => with this sign of R the vector part is",'(M^2/4) a^2 (dzB)^2' if abs(ratio)==1 else '??')
# tensor check for overall sign: h_xy(t,z)
h=sp.Function('h')(t,z); g2=sp.diag(1,-1,-1,-1)*a**2; g2[1,2]=g2[2,1]=-a**2*e*h; gi2=g2.inv().applyfunc(lambda f:ser(f)); 
G=[[[sum(gi2[i,l]*(sp.diff(g2[l,j],X[m])+sp.diff(g2[l,m],X[j])-sp.diff(g2[j,m],X[l])) for l in range(4))/2 for m in range(4)] for j in range(4)] for i in range(4)]
R=sum(gi2[j,m]*Ric(j,m) for j in range(4) for m in range(4) if gi2[j,m]!=0); Rh=c(ser(sp.expand(ser(sp.sqrt(-g2.det()))*R)),2); Eh=EL(Rh,h).subs(sp.Function('a',positive=True)(t),1).doit()
print('GR sign: EL_h (a=1) =',sp.simplify(Eh),' [positive-energy graviton L=(M^2/4)(h_t^2-h_z^2) has EL=-(M^2/2)(h_tt-h_zz)]')
# relic Hamiltonian: p_i=-q_i, p_0=eps (all comoving, a=1)
q,mu,ph,Ve,Be,m=sp.symbols('q mu phi V B m',real=True); E=sp.Function('E'); sn=sp.sqrt(1-mu**2)*sp.cos(ph)
g3=sp.Matrix([[1-e**2*Be**2,e*Be],[e*Be,-1]]).inv(); e1,e2=sp.symbols('e1 e2')
eps=E(q)+e*e1+e**2*e2; px=-q*sn; U0=sp.series(sp.solve(g3[0,0]*u0**2+2*g3[0,1]*u0*e*Ve+g3[1,1]*e**2*Ve**2-1,u0)[1],e,0,3).removeO()
if sp.simplify(U0.subs(e,0))!=1: U0=sp.series(sp.solve(g3[0,0]*u0**2+2*g3[0,1]*u0*e*Ve+g3[1,1]*e**2*Ve**2-1,u0)[0],e,0,3).removeO()
up0=g3[0,0]*U0+g3[0,1]*e*Ve; upx=g3[1,0]*U0+g3[1,1]*e*Ve; om=ser(up0*eps+upx*px); gpp=ser(g3[0,0]*eps**2+2*g3[0,1]*eps*px+g3[1,1]*px**2-q**2*(1-sn**2))
Q2=ser(om**2-gpp); d=sp.expand(Q2-q**2); dq=ser(d/(2*q)-d**2/(8*q**3)); E1_,E2_=sp.symbols('Ep Epp'); eq=ser(om-(E(q)+E1_*dq+E2_*dq**2/2))
s1=sp.solve(eq.coeff(e,1),e1)[0]; print('relic H1 - [q.B - (q - v E) n.V] =',sp.simplify(s1-(q*sn*Be-(q-E1_*E(q))*sn*Ve)),'   (w q = q - vE)')
s2=sp.solve(eq.coeff(e,2).subs(e1,s1),e2)[0]; av=sp.integrate(sp.integrate(sp.expand(s2),(ph,0,2*sp.pi)),(mu,-1,1))/(4*sp.pi); av=sp.simplify(av); print('<H2> =',av)
# <H2> int q^2 f0 = -W0/2 V^2 with W0=-(1/3) int q^2 (q f0') E w
Ef=E(q); f0=sp.Function('f')(q); w=1-sp.diff(Ef,q)*Ef/q
I1=(q**2*f0*av.subs({E1_:sp.diff(Ef,q),E2_:sp.diff(Ef,q,2)})); I2=sp.Rational(1,6)*q**3*sp.diff(f0,q)*Ef*w*Ve**2
bd=sp.simplify(I1-I2); f_=sp.integrate(0,q); P=-sp.Rational(1,6)*q**3*f0*Ef*w*Ve**2
print('q^2 f0<H2> - (1/6) q^3 f0\' E w V^2 - d/dq(boundary) =',sp.simplify(sp.expand(bd-sp.diff(P,q))))
