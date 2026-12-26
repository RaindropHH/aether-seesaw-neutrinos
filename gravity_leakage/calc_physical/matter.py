"""Step 2. Forward 'Compton' form N_A(k) of species A in the soft limit p<<k, p on shell (p^2=0).
Average action density for h(x)=h e^{-ikx}+b e^{+ikx} at 2nd order, matter tree included, = b^T N h.
Normalised to T^{00}=1.  With one-loop action  L_eff=(i/2) int d4k/(2pi)^4 Tr K^{-1}N,
 speed^2 shift: dc^2 = -2 L_eff/T00 = + int d4k_E/(2pi)^4 Tr[K^{-1} N]_{w=i w_E}.
Entries are computed one pair of basis metrics (b,h) at a time; k=|k| set to 1 (N is homogeneous of degree 0)."""
import sympy as sp, pickle, os, sys
R=sp.Rational; r=range(4)
w=sp.symbols('w'); k=sp.Integer(1)
E=sp.symbols('E'); n1,n2,n3=sp.symbols('n1 n2 n3')
xi=sp.symbols('xi')
eta=sp.diag(1,-1,-1,-1)
pairs=[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
kl=sp.Matrix([w,0,0,-k]); ku=eta*kl
pn=sp.Matrix([1,-n1,-n2,-n3]); pl=E*pn
kk=w**2-k**2; pk=(w-k*n3)       # p.k/E
def unit(i):
    M=sp.zeros(4,4); a,b=pairs[i]; M[a,b]=1; M[b,a]=1; return M
def coefs(e):
    e=sp.Poly(sp.expand(e),E); return [e.coeff_monomial(E**i) for i in range(3)]
def timesinv(e,s):
    """e(E) * 1/(p+s k)^2 up to E^2 ; 1/(kk+2 s E pk)"""
    c=coefs(e); x=-2*s*pk/kk; inv=[1/kk,x/kk,x*x/kk]
    return sp.Matrix([c[0]*inv[0], c[0]*inv[1]+c[1]*inv[0], c[0]*inv[2]+c[1]*inv[1]+c[2]*inv[0]])
def onshell(e):
    # n1^2 = 1-n2^2-n3^2
    e=sp.together(e); num,den=sp.fraction(e); num=sp.rem(sp.expand(num),n1**2+n2**2+n3**2-1,n1)
    return sp.cancel(num/den)
def geo(X,Y):
    """X=h (e^{-ikx}), Y=b"""
    hu=eta*X*eta; bu=eta*Y*eta
    th=(eta*X).trace()/2; tb=(eta*Y).trace()/2
    m=hu*eta*bu; g2=m+m.T
    s2=th*tb-(eta*X*eta*Y).trace()/2
    return hu,bu,th,tb,g2,s2
def dot(x,y): return (x.T*y)[0]
def scalar(X,Y):
    hu,bu,th,tb,g2,s2=geo(X,Y)
    g1h,g1b=-hu,-bu
    sea=dot(pl,(g2+th*g1b+tb*g1h+s2*eta)*pl)
    tot=sp.Matrix([0,0,coefs(sea)[2]])
    R1=lambda Z: dot(ku,Z*ku)-kk*(eta*Z).trace()
    for s,A,B,RA,RB in ((1,g1h+th*eta,g1b+tb*eta,R1(X),R1(Y)),(-1,g1b+tb*eta,g1h+th*eta,R1(Y),R1(X))):
        q=pl+s*kl
        tot-=timesinv((dot(q,A*pl)+xi*RA)*(dot(pl,B*q)+xi*RB),s)
    return tot/2
def fermion(X,Y):
    hu,bu,th,tb,g2,s2=geo(X,Y)
    V1h=-hu/2+th*eta; V1b=-bu/2+tb*eta
    V2=R(3,8)*g2-th*bu/2-tb*hu/2+s2*eta
    tot=sp.Matrix([0,0,coefs(2*dot(pl,V2*pl))[2]])
    for s,A,B in ((1,V1h,V1b),(-1,V1b,V1h)):
        q=pl+s*kl; m=(pl+q)/2
        a=A*m; b=B*m
        tr=2*(dot(pl,b)*dot(q,a)-dot(pl,eta*q)*dot(b,eta*a)+dot(pl,a)*dot(b,q))
        tot-=timesinv(tr,s)
    return tot/2
def photon(X,Y):
    hu,bu,th,tb,g2,s2=geo(X,Y)
    g1h,g1b=-hu,-bu
    n=[n1,n2,n3]; tot=sp.zeros(3,1)
    for i in range(3):
        eps=sp.zeros(4,1)
        for j in range(3): eps[j+1]=-((1 if i==j else 0)-n[i]*n[j])
        F=pn*eps.T-eps*pn.T; Fu=eta*F*eta
        first=lambda g1,t: g1*F*eta+eta*F*g1.T+t*Fu
        S2=g2*F*eta+eta*F*g2.T+g1h*F*g1b.T+g1b*F*g1h.T+th*(g1b*F*eta+eta*F*g1b.T)+tb*(g1h*F*eta+eta*F*g1h.T)+s2*Fu
        tot[2]+=-R(1,2)*(F.T*S2).trace()
        Vh=first(g1h,th); Vb=first(g1b,tb)
        for s,A,B in ((1,Vh,Vb),(-1,Vb,Vh)):
            # J^n=-q_m V^{mn}; V O(E), J.J O(E^2)+..., leading: q->s k
            J=(kl.T*A); Jb=(kl.T*B)
            tot[2]+=(J*eta*Jb.T)[0]/kk
    return tot/4      # two polarisations, T00=2E^2 for complex A
def build(name):
    fn={'S':scalar,'F':fermion,'V':photon}[name]
    M=sp.zeros(10,10); low=[]
    for i in range(10):
        for j in range(i,10):
            t=fn(unit(j),unit(i)); low.append(onshell(t[1])); low.append(sp.cancel(t[0]))
            M[i,j]=onshell(t[2]); M[j,i]=M[i,j].subs(w,w)
    pickle.dump((M,low),open(f'N_{name}.pkl','wb'))
def load(name): return pickle.load(open(f'N_{name}.pkl','rb'))[0]
if __name__=='__main__':
    if len(sys.argv)>1: build(sys.argv[1]); print(sys.argv[1],'done'); sys.exit()
    o={A:load(A) for A in 'SFV'}
    for A in 'SFV':
        low=pickle.load(open(f'N_{A}.pkl','rb'))[1]; print(A,'nonzero O(p^0),O(p^1) terms:',set(low)-{0})
    pt={n1:R(2,7),n2:R(3,7),n3:R(6,7),w:R(5,3)}
    x=sp.symbols('x0:4'); g=sp.Matrix([kl[a]*x[b]+kl[b]*x[a] for a,b in pairs])
    for A,B in (('S','F'),('F','V'),('S','V')):
        print(A,B,'k.(N_A-N_B)=',[sp.expand(z) for z in ((o[A]-o[B])*g).subs(pt)])
    print('S alone:',[sp.expand(z) for z in (o['S']*g).subs(pt)])
