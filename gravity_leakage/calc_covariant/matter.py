"""Forward on-shell amplitude  M_s(p;k|h,h) = seagull - rainbow, quadratic in a metric fluctuation h(k)h(-k), for
scalar (xi), Dirac/Weyl fermion, photon.  Matter effective kinetic function = p^2 - m^2 + <M>.
sqrt(-g)g^{mn}=eta+A+B ; symmetric-gauge vierbein for the fermion; spin connection drops (linear: symmetric gauge;
quadratic: antisymmetric in mn while <h_ma h_na> is symmetric).  delta v = -<M>/(2E^2)."""
import sympy as sp
eta=sp.diag(1,-1,-1,-1); R4=range(4); H2=sp.Rational(1,2)
def lin(h):
    hu=eta*h*eta; tr=(eta*h).trace(); hh=eta*h*eta*h*eta; t2=(eta*h*eta*h).trace(); s2=tr**2/8-t2/4
    return hu,tr,hh,s2
dot=lambda a,b: (a.T*eta*b)[0]           # upper-upper
low=lambda a: eta*a
def scalar(h,p,k,xi=0,m2=0,parts=False):
    hu,tr,hh,s2=lin(h); pl=low(p); ql=low(p+k); kl=low(k)
    A=eta*tr/2-hu; B=eta*s2-hu*tr/2+hh
    R1=(kl.T*hu*kl)[0]-dot(k,k)*tr
    V=(pl.T*A*ql)[0]-m2*tr/2-xi*R1
    sg=(pl.T*B*pl)[0]-m2*s2
    return sg,-V*V, dot(p+k,p+k)-m2
def fermion(h,p,k,m2=0):
    """massless or Dirac mass m; spin-averaged ubar..u (ubar u=2m)"""
    hu,tr,hh,s2=lin(h); pl=low(p); qv=p+k
    Af=eta*tr/2-hu/2; Bf=eta*s2-hu*tr/4+sp.Rational(3,8)*hh
    # seagull: ubar g_a u =2p_a ;  - m s2 * ubar u = -2 m2 s2
    sg=2*(pl.T*Bf*pl)[0]-2*m2*s2
    a=Af*low(2*p+k)/2                      # vertex = aslash - m tr/2
    b=tr/2
    # 1/2 Tr[(p+m)(a - m b)(q+m)(a - m b)] with commuting numbers
    t=2*dot(p,a)*dot(a,qv)-dot(a,a)*dot(p,qv)        # 1/4Tr[p a q a]
    t+= m2*(b*b*dot(p,qv) + dot(a,a) + m2*b*b - 2*b*dot(a,qv) - 2*b*dot(p,a))
    return sg/1, -2*t, dot(qv,qv)-m2
def photon(h,p,k,eps):
    hu,tr,hh,s2=lin(h); F=low(p)*low(eps).T-low(eps)*low(p).T; ql=low(p+k)
    # sqrt g g^{ma}g^{nb}F_ab F_mn ; g^-1 = eta - hu + hh
    # chi1.F = tr/2 F^ - hu F eta - eta F hu
    Fup=eta*F*eta
    c1F=tr/2*Fup-(hu*F*eta+eta*F*hu)
    # chi2.F contracted with F : s2 FF - tr/2 *2 (hu F eta) + 2 hh F eta + hu F hu
    con=lambda X: sum(X[a,b]*F[a,b] for a in R4 for b in R4)
    c2FF=s2*con(Fup)-tr/2*con(hu*F*eta+eta*F*hu)+con(hh*F*eta+eta*F*hh)+con(hu*F*hu)
    sg=-H2*c2FF
    J=(ql.T*c1F).T                          # upper index
    return sg, (J.T*eta*J)[0], dot(p+k,p+k)
def total(t): return t[0]+t[1]/t[2]
if __name__=='__main__':
    # EXACT kinematics: rational points, massless on-shell p
    import random; random.seed(3); R=lambda: sp.Rational(random.randint(-30,30),7)
    e1=sp.Matrix([0,1,0,0]); 
    def kin():
        # p=(5,0,3,4)*s , transverse pol: x and (0,0,4,-3)/5
        s=R()+9; p=sp.Matrix([5,0,3,4])*s; return p,[sp.Matrix([0,1,0,0]),sp.Matrix([0,0,sp.Rational(4,5),-sp.Rational(3,5)])]
    def sym(): 
        m=sp.Matrix(4,4,lambda i,j:R()); return m+m.T
    def pol(f,h1,h2):   # polarised bilinear
        return (total(f(h1+h2))-total(f(h1-h2)))/4
    print('Weyl: M_s[eta,eta] (must vanish for photon, fermion, xi=1/6 scalar)')
    p,E2=kin(); k=sp.Matrix([R(),R(),R(),R()])
    fs={'scalar xi=0':lambda h,p,k:scalar(h,p,k),'scalar xi=1/6':lambda h,p,k:scalar(h,p,k,sp.Rational(1,6)),
        'fermion':lambda h,p,k:fermion(h,p,k)}
    ph=lambda h,p,k:tuple()
    def phot(h1,h2,p,k): return sum(pol(lambda h:photon(h,p,k,e),h1,h2) for e in E2)/2
    for n,f in fs.items():
        # scalar with xi: subtract p-independent mass term (xi R)^2 handled separately
        print('  ',n, pol(lambda h:f(h,p,k),eta,eta))
    print('   photon', phot(eta,eta,p,k))
    print('Ward: B[k xi, h] symmetrised over k->-k must be species independent')
    for t in range(3):
        p,E2=kin(); k=sp.Matrix([R(),R(),R(),R()]); x=sp.Matrix([R(),R(),R(),R()]); kl=low(k)
        g=kl*x.T+x*kl.T; h=sym()
        S=lambda F: (F(k)+F(-k))/2
        print('  ',[S(lambda kk:pol(lambda hh:f(hh,p,kk),g,h)) for f in fs.values()], S(lambda kk:phot(g,h,p,kk)))
