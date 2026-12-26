"""Referee route 1 (by hand, checked here by sympy). c13=0.
Lower-index u_i: a_i=d_t u_i - d_i h00/2, F_ij=d_i u_j-d_j u_i, theta. Transverse u_i never meets the metric => c1 and spin 1 drop out.
Longitudinal: c14|al w+A|^2 - c2|be w+B|^2, w integrated out => -(M^2/2) c14 c2 |R_00|^2/(c14 W^2-c2 k^2): vanishes if c14=0 or c2=0.
GR response to a source of R_00 is (mod gauge) h = phi*diag(1,1,1,1): a fluctuating Newtonian potential.
Static normalisation: G_N=G/(1-c14/2) => <phi phi>=2c14/(2-c14)/(M^2k^2) * s^2/(s^2+y^2).  Then use one-particle Hamiltonians."""
import sympy as sp
y,p,c,xi,s=sp.symbols('y p c xi s',positive=True); w=sp.symbols('w',real=True); I=sp.I; R=sp.Rational
def avg(e): # over cos and sign of w
    e=sp.expand(e); e=(e+e.subs(w,-w))/2; return sp.integrate(sp.expand(e),(c,-1,1))/2
# -- integrate out w
W,k,c14,c2,h0,hs,u,ub,h0b,hsb=sp.symbols('W k c14 c2 h0 hs u ub h0b hsb')
# e^{-iWt+ikz}; a=-iW u - i k h0/2 ; theta (upper u^z=-(u - h_0z), h_0z=0) = -ik u - iW hs/2 (hs=sum of g_ij=-(1-h_ii) => sqrt gamma ~ -hs/2 -> +iW hs/2)
a=-I*W*u-I*k*h0/2; ab=I*W*ub+I*k*h0b/2; th=-I*k*u+I*W*hs/2; thb=I*k*ub-I*W*hsb/2
L=c14*a*ab-c2*th*thb
sol=sp.solve([sp.diff(L,u),sp.diff(L,ub)],[u,ub],dict=True)[0]; Le=sp.factor(sp.simplify(L.subs(sol))); print('L_eff/(M^2/2) =',Le)
# -- speeds in g00=1+phi, gij=-(1-phi). N=sqrt(g00/|gii|)=1+phi+phi^2/2
V=R(1,2)+avg(sp.Integer(0))+ (-R(2,3)/(1+y**2))      # photon: i dW/dt = S.p N W ; <(S.khat)^2>=2/3
# fermion: H=1/2{N,sigma.p}: 1/4 (p+Q)^2 (Z+Q)/(Z^2-q^2), <Q>=p+k c, Q^2=q^2
Z=p+I*w; q2=1+2*p*c+p**2; Q=p+c
num=(p**2+q2)*Z+(p**2+q2)*Q+2*p*Z*Q+2*p*q2
F1=sp.diff(num/(Z**2-q2),p).subs(p,0); F=R(1,2)+R(1,4)*sp.simplify(avg(sp.simplify(F1*(1+w**2)**2))/(1+w**2)**2).subs(w,y)
# scalar: E^2 A - p^2 B, A=1-2phi+3phi^2/2, B=1-phi^2/2, xi R sqrt(g)
def Rlin(): # linear R for h=diag(1,1,1,1) e^{-ikx}: R1=k_m k_n h^mn - k^2 tr h (up to overall sign conv.), k0=i w, |k|=1
    k2=-w**2-1; return (-w**2+1)-k2*(1-3)
R1=Rlin()
S={}
for sg in (1,-1):
    vert=-2*p*Z-sg*xi*R1                         # phi-phi-Phi vertex, E=p on shell ; both signs of the xi convention
    M=(R(3,2)*p**2+R(1,2)*p**2)-vert**2/(Z**2-q2)
    M2=sp.diff(M,p,2).subs(p,0)/2
    S[sg]=sp.factor(sp.simplify(-avg(sp.simplify(M2*(1+w**2)**3))/(1+w**2)**3/2).subs(w,y))
VF=sp.factor(sp.simplify(V-F)); print('V-F =',VF,' (their t_VF/2 / <phi phi> = 1/(3(1+y^2)^2))')
th_=(3*y**6+y**4-5*y**2-3-12*xi*(3*y**6+y**4-3*y**2-1)+4*xi**2*(27*y**6+9*y**4-3*y**2-1))/(1+y**2)**3/6
for sg in S: print('S-F minus theirs (xi_cov), sign',sg,':',sp.factor(sp.simplify(S[sg]-F-th_)))
f=s**2/(s**2+y**2)
def J(e,o4): return sp.simplify(sp.integrate(sp.apart(sp.together(e*f/((1+y**2) if o4 else 1)),y),(y,0,sp.oo))*2/sp.pi)   # coefficient of X0 : 2/pi * int_{0}^{oo} *2/2 * <phi phi>
for o in (1,0):
    j=sp.factor(J(VF,o)); print('kVF/(2c14/(2-c14)) O4' if o else 'kVF |k|',j,' ->',sp.limit(j,s,sp.oo),'(times c14)')
    j=sp.factor(J(sp.simplify((S[1]-F).subs(xi,0)),o)); print('   kSF xi=0',j)
