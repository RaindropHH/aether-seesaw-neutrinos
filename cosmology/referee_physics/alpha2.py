"""alpha1, alpha2 for c13=0 by my own route: static+slowly moving pair, gauge-invariant two-body interaction.
Quadratic action in gauge B-free ADM variables with a GENERAL scalar aether perturbation W (Einstein-aether, not unitary gauge) + matter source T^{mu nu}=m g v^mu v^nu; solve, form L_int=(1/2)h.T of particle 2 moving with the same w;
compare with the PPN two-body Lagrangian for common velocity w relative to the frame:  G_N m m'/r {1 - w^2/2 - (n.w)^2/2 - (a1/2) w^2 + (a2/2)[w^2-(n.w)^2]}.
Fourier: (w.k)^2/k^4 <-> [w^2-(n.w)^2]/(8 pi r)  ; 1/k^2 <-> 1/(4 pi r).  omega = k.w."""
import sympy as sp
om,k=sp.symbols('omega k',positive=True); c14,c2,w,mu,e=sp.symbols('c14 c2 w mu e',positive=True)
# metric h_{mn}, momentum along z, polarisations; u_i longitudinal W. signature +---; build linearised Einstein quadratic form from the Fierz-Pauli Lagrangian directly.
import itertools
eta=sp.diag(1,-1,-1,-1); idx=[(i,j) for i in range(4) for j in range(i,4)]
hs=sp.symbols('h0:10'); hc=sp.symbols('g0:10'); W,Wc=sp.symbols('W Wc')
def mat(s):
    m=sp.zeros(4)
    for (i,j),x in zip(idx,s): m[i,j]=x; m[j,i]=x
    return m
h=mat(hs); g=mat(hc)                 # h ~ e^{-i om t + i k z}, g = conjugate amplitude (independent)
d=[-sp.I*om,0,0,sp.I*k]; dc=[sp.I*om,0,0,-sp.I*k]     # lower-index derivatives on h and on g
up=lambda m:eta*m*eta; tr=lambda m:sum(eta[i,i]*m[i,i] for i in range(4)); D=[eta[i,i]*d[i] for i in range(4)]; Dc=[eta[i,i]*dc[i] for i in range(4)]
# Fierz-Pauli L = (M^2/8)*[ d_a h_mn d^a h^mn - 2 d_a h^am d^b h_bm + 2 d_a h^am d_m h - d_a h d^a h ]  (positive-energy graviton, L=(M^2/2)*sqrt(-g)*(-R in this sign convention))
hu,gu=up(h),up(g); T1=sum(d[a]*Dc[a] for a in range(4))*sum(h[i,j]*gu[i,j] for i in range(4) for j in range(4))
dv=[sum(d[a]*hu[a,m] for a in range(4)) for m in range(4)]; dvc=[sum(dc[a]*gu[a,m] for a in range(4)) for m in range(4)]
T2=sum(dv[m]*dvc[m]*eta[m,m] for m in range(4)); T3=(sum(dv[m]*dc[m] for m in range(4))*tr(g)+sum(dvc[m]*d[m] for m in range(4))*tr(h))/2; T4=sum(d[a]*Dc[a] for a in range(4))*tr(h)*tr(g)
FP=sp.Rational(1,8)*2*(T1-2*T2+2*T3-T4)             # x2: real field -> h h* ; units M^2=1
# aether part (gravity_leakage eq Lu re-derived below): a_z = dt u_z - (1/2) d_z h00 ; theta = div u with u^mu lower comps (1+h00/2, u_i)
az=-sp.I*om*W-sp.I*k*h[0,0]/2; azc=sp.I*om*Wc+sp.I*k*g[0,0]/2
th=-sp.I*k*W+sp.I*k*h[0,3]+sp.I*om/2*(h[1,1]+h[2,2]+h[3,3]); thc=sp.I*k*Wc-sp.I*k*g[0,3]-sp.I*om/2*(g[1,1]+g[2,2]+g[3,3])
AE=sp.Rational(1,2)*2*(c14*az*azc-c2*th*thc)
# source: L=-(1/2) h_{mn}T^{mn}; vector v=(1, w_T, 0, w_L) with w_L=w mu, om=k w mu
vL=om/k; vT=sp.sqrt(w**2-vL**2); v=[1,vT,0,vL]; ga=1/sp.sqrt(1-w**2); T=sp.Matrix(4,4,lambda i,j:ga*v[i]*v[j])
# gauge check: FP+AE invariant under h->h+d xi+.., u_i -> u_i + d_i xi_0 (u_mu background (1,0)): du_i = d_i xi^0, h_0i etc.
x0,x3=sp.symbols('x0 x3'); dh=sp.zeros(4); xi=[x0,0,0,x3]
for i in range(4):
    for j in range(4): dh[i,j]=d[i]*xi[j]+d[j]*xi[i]
L=FP+AE; sub={s:dh[i,j] for (i,j),s in zip(idx,hs)}; sub[W]=d[3]*x0
print('gauge invariance residual:',sp.simplify(sp.expand(L.subs(sub,simultaneous=True))))
# restrict to scalar+vector response: gauge fix h03=0,h33=... choose h_{0z}=0 and h_{zz}=0 ; solve all others
fix={hs[idx.index((0,3))]:0,hc[idx.index((0,3))]:0,hs[idx.index((3,3))]:0,hc[idx.index((3,3))]:0,hs[idx.index((1,3))]:0,hc[idx.index((1,3))]:0,hs[idx.index((2,3))]:0,hc[idx.index((2,3))]:0}
src=-sp.Rational(1,2)*sum(T[i,j]*g[i,j] for i in range(4) for j in range(4))
Lt=sp.expand((L+src).subs(fix)); un=[s for s in hs if s not in fix]+[W]; uc=[s for s in hc if s not in fix]+[Wc]
sol=sp.solve([sp.diff(Lt,q) for q in uc],un,dict=True)[0]
amp=sum(T[i,j]*h[i,j] for i in range(4) for j in range(4)).subs(fix).subs(sol)      # L_int = -(1/2) h.T/gamma' (per dt, T has one gamma: m gamma v v -> particle Lagrangian -m/(2) gamma h v v) : same T
V=sp.simplify(-amp/2)                                         # Fourier amplitude of L_int (M=1,m=1)
S=sp.series(sp.simplify(V.subs(om,k*w*mu)).subs(w,e*w),e,0,3).removeO(); S=sp.expand(sp.simplify(S*k**2))
A0=sp.simplify(S.coeff(e,0)); A2=sp.expand(sp.simplify(S.coeff(e,2)/w**2/A0)); X=sp.simplify(A2.coeff(mu,0)); Y=sp.simplify(A2.coeff(mu,2))
print('A0 =',A0,' (=1/2 * 2/(2-c14)... G_N/G=',sp.simplify(A0*2),')')
# position space: w^2 X + Y (w.khat)^2 -> w^2 X + (Y/2)(w^2-(n.w)^2) ; PPN: w^2(-1/2 -a1/2 + a2/2) + (n.w)^2(-1/2 - a2/2)
a2=sp.simplify(Y-1); a1=sp.simplify(2*(-sp.Rational(1,2)+a2/2-X-Y/2)); print('alpha1 =',sp.factor(a1),'\nalpha2 =',sp.factor(a2))
print('minus quoted formula:',sp.simplify(a2-c14*(c14*(1+2*c2)-c2)/(c2*(2-c14))), ' numeric c14=2e-7,c2=2.47e-3:',a2.subs({c14:2e-7,c2:2.47e-3}).evalf(6))
