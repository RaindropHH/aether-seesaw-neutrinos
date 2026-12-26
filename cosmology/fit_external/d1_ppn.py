"""Independent derivation of alpha1, alpha2 in khronometric gravity (c13=0) from a point mass moving at small velocity v in the preferred frame, linear in the mass, O(v^2) (h00) and O(v) (h0i).
Unitary gauge (preferred time = t): S=(M^2/2) int N sqrt(h)[K_ij K^ij-(1+lam)K^2+R3+alp (d_i lnN)^2] - m int sqrt(N^2-h_ij(dx+N^i dt)(dx+N^j dt)).
Then a time re-definition t->t+xi puts g_00 in the PPN gauge (h_ij isotropic, no chi_,tt in g00). Fourier: d_t -> -i w, w=k.v."""
import sympy as sp
k,w,M,m,al,la,v,mu=sp.symbols('k omega M m alpha lambda v mu',real=True); G=1/(8*sp.pi*M**2)
f,p,B=sp.symbols('phi psi B'); fc,pc,Bc=sp.symbols('phic psic Bc')   # field and conjugate
# quadratic L (scalars): N=1+phi, N_i=d_i B, h_ij=(1-2psi)delta. psidot->-iw psi, lap->-k^2
pd,pdc=-sp.I*w*p,sp.I*w*pc; lap=-k**2
quad=lambda a,b:a*b
KK=-(6+9*la)*pd*pdc-(4+6*la)*(pd*lap*Bc+pdc*lap*B)/2-la*k**4*B*Bc
R3=2*(f*lap*pc+fc*lap*p)+2*k**2*p*pc     # 4 phi lap psi + 2(d psi)^2 (symmetrised)
L=2*M**2/2*(KK+R3+al*k**2*f*fc)      # factor 2: real field, +-k pair
# source: -m[phi(1+v^2/2)+psi v^2 + N_i-coupling]; ds^2 = N^2dt^2 - h_ij(dx^i+N^i dt)(dx^j+N^j dt): -m sqrt(...) -> +m v^i N_i ; v^i d_i B -> i k.v B = i w B ; conj: -i w Bc
S=-m*(1+v**2/2)*fc-m*v**2*pc+m*(-sp.I*w)*Bc
eq=[sp.diff(L+S,x) for x in (fc,pc,Bc)]; sol=sp.solve(eq,(f,p,B),dict=True)[0]
sol={a:sp.simplify(b) for a,b in sol.items()}
# expand for small velocity: w = k v mu
e=sp.symbols('e'); sm=lambda x,n:sp.simplify(sp.series(x.subs(v,e*v).subs(w,e*k*v*mu),e,0,n+1).removeO().subs(e,1))
f_,p_,B_=[sm(sol[x],n) for x,n in ((f,2),(p,2),(B,1))]; print('phi=',sp.factor(f_)); print('psi=',sp.factor(p_)); print('B=',sp.factor(B_))
# transverse shift: (M^2/4) k^2 |S_i|^2 + m v_T.S -> S = -2 m v_T/(M^2 k^2)   (alpha, lambda independent)
# metric (+---): h00=2 phi, h0i = -N_i , h_ij=-(1-2psi). time change t=t'+xi: h00 += 2 xi_t , h0i += d_i xi.
# PPN (sources moving, linear in m, frame at rest): U=Gn m/r -> 4 pi Gn m/k^2 =: u ; g00=1-2U-4Phi1 with rho -> 1-2U-3 v^2 U with conserved mass m (rho*=rho(1+v^2/2+3U)) ; g0i=(1/2)(7+a1-a2)V_i+(1/2)(1+a2)W_i, V=vU, W_i=v_i U + d_i d_t chi (chi=-Gn m r, lap chi=-2U)
# => W_i-V_i = d_i chi_t :  chi= 2u/k^2 ; V_i long: v.k ; h0i long scalar part: h0i = d_i Q , with v_i = v_T + khat(khat.v)
Gn=sp.symbols('G_N'); u=4*sp.pi*Gn*m/k**2; a1,a2,xi=sp.symbols('a1 a2 xi')
# leading: phi=-u -> G_N
GN=sp.simplify(sp.solve(sp.Eq(f_.subs(v,0),-u),Gn)[0]); print('G_N/G =',sp.simplify(GN/G),'  psi/phi at v=0:',sp.simplify(p_.subs(v,0)/f_.subs(v,0)))
# spatial metric: psi = -? U requires O(v^2) not needed. h00 condition: 2 phi + 2(-i w) xi = -2u -3 v^2 u
xis=sp.simplify(sp.solve(sp.Eq(2*f_-2*sp.I*k*v*mu*xi,(-2*u-3*v**2*u).subs(Gn,GN)),xi)[0]); print('xi has no 1/v pole:',sp.simplify(xis))
h0L=-(sp.I*k*B_)+sp.I*k*xis        # component along khat
VL=v*mu*u; WL=VL+sp.I*k*(-sp.I*k*v*mu)*(2*u/k**2)*(-1)*(-1)   # d_i d_t chi -> (ik)(-iw) chi = k w chi = 2u v mu ; sign from chi def: chi=-Gm r -> FT of -r is +8pi/k^4 => chi= +2u/k^2
WLt=VL-2*VL                        # W_i = v_i U + (n.v) n_i ... => W long = V long - 2 V long  (div(W) = -div V since d_i W_i = d_t U = -d_i V_i ... )
h0T=-(-2*m/(M**2*k**2))            # coefficient of v_T: h0T = -S
pV,pW=(7+a1-a2)/2,(1+a2)/2
s=sp.solve([sp.Eq(h0L/(sp.I if False else 1),((pV*VL+pW*WLt)).subs(Gn,GN)),sp.Eq(h0T,((pV+pW)*u).subs(Gn,GN))],(a1,a2),dict=True)
print(s)
r=s[0]; A1,A2=[sp.factor(sp.simplify(r[x])) for x in (a1,a2)]; print('alpha1 =',A1,'\nalpha2 =',A2)
lit1=-4*al; lit2=al*(-la+al*(1+2*la))/((al-2)*(-1)*la)
print('minus literature (Blas-Sanctuary 1105.5149 eq 46, beta=0):',sp.simplify(A1-lit1),sp.simplify(A2-lit2))
c14,c2=al,la; ae=-2*al+3*al*(3*la+al)/((2-al)*3*la); print('minus Einstein-aether (Gupta et al eq 14, c_sigma=0, c_theta=3c2):',sp.simplify(A2-ae))
print('small alpha:',sp.series(A2,al,0,3))
for c in (2e-7,1e-8,3.2e-9,1e-9):
    for l in (2.47e-3,5e-3,2.8e-4,1e-6): print('c14=%g c2=%g alpha1=%.3e alpha2=%.4e  -c14/2 =%.4e'%(c,l,A1.subs({al:c,la:l}),A2.subs({al:c,la:l}),-c/2))
import numpy as np
F2=sp.lambdify((al,la),A2); g=np.geomspace(1e-9,1e-3,4000)
for l in (2.47e-3,5e-3,2.8e-4):
    a=abs(F2(g,l))
    for lim in (4e-7,1e-7,1.6e-9): ok=g[a<lim]; print('c2=%g |alpha2|<%g: c14 < %.3e'%(l,lim,ok[np.r_[True,np.diff(np.log(ok))<.01]].max()),' other allowed branch:',(ok[ok>10*lim].min(),ok[ok>10*lim].max()) if (ok>10*lim).any() else None)
