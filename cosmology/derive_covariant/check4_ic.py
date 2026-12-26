"""Check 4. Regular adiabatic super-horizon series in the radiation era incl. first matter correction (a ~ t+om t^2/4), c14->0, W=S1=0 early.
Unknown power series in t solved order by order from the full synchronous equations. zeta normalised to eta(0)=1."""
import sympy as sp
t,k,c,R,Rb,om=sp.symbols('t k c R R_b om'); c2=sp.Rational(2,3)*(c-1)   # c=1+3c2/2=G/G_cosmo ; R=rho_nu/rho_r
Rc=1-Rb                                                          # cdm, baryon fraction of matter
eps=sp.Symbol('eps')                                            # book-keeping: om->eps om, k->sqrt? use orders (k t)^n (om t)^m, m<=1
O=[(i,j) for i in (0,2,4) for j in (0,1)]
un=[]
def ser(n,terms):
    s=0
    for i,j in terms:
        v=sp.Symbol(f'{n}_{i}{j}'); un.append(v); s+=v*(k*t)**i*(om*t)**j
    return s
lo=[(2,0),(2,1)]
h=ser('h',lo); eta=1+ser('e',lo); dg=ser('dg',lo); dn=ser('dn',lo); dc=ser('dc',lo); db=ser('db',lo); sg=ser('s',lo)
tg=k*ser('tg',[(3,0),(3,1)]); tn=k*ser('tn',[(3,0),(3,1)]); tu=k*ser('tu',[(3,0),(3,1)])
F3=ser('F3',[(3,0),(3,1)])
a=t+om*t**2/4; H=sp.series(sp.diff(a,t)/a,t,0,4).removeO()       # H^2 = (rho_r+rho_m)/3Mc: rho_m/rho_r=om t(1+om t/4)
H=1/t+om/4-om**2*t/16
y=om*t                                                           # rho_m/rho_r to first order in om
a2=lambda r: 3*c*H**2*r                                          # a^2 rho_i/M^2, r=fraction
fr=1-y; fm=y
D=sp.diff
drho=a2(fr)*((1-R)*dg+R*dn)+a2(fm)*(Rc*dc+Rb*db); q=a2(fr)*sp.Rational(4,3)*((1-R)*tg+R*tn)+a2(fm)*Rb*tg; X=D(h,t)/2
hda=-(a2(fr)*sp.Rational(4,3)+a2(fm))/2/c                        # a^2 Hdot, 2M^2 c Hdot=-(rho+P)
eqs=[k**2*eta-H*X+drho/2-sp.Rational(3,2)*c2*H*(tu+X), k**2*D(eta,t)-q/2-c2/2*k**2*(tu+X),
 D(h,t,2)+6*D(eta,t,2)+2*H*(D(h,t)+6*D(eta,t))-2*k**2*eta+3*a2(fr)*sp.Rational(4,3)*R*sg,
 D(dg,t)+sp.Rational(4,3)*tg+2*D(h,t)/3, D(dn,t)+sp.Rational(4,3)*tn+2*D(h,t)/3, D(dc,t)+X, D(db,t)+tg+X,
 (1+sp.Rational(3,4)*Rb*y/(1-R))*D(tg,t)+H*sp.Rational(3,4)*Rb*y/(1-R)*tg-k**2*dg/4,                 # tight coupling, first order in om
 D(tn,t)-k**2*(dn/4-sg), 2*D(sg,t)-sp.Rational(8,15)*tn-sp.Rational(4,15)*D(h,t)-sp.Rational(8,5)*D(eta,t)+sp.Rational(3,5)*k*F3, D(F3,t)-sp.Rational(6,7)*k*sg,
 (k**2-3*hda)*tu+k**2*X]
# collect: keep lowest k-order for each equation, om^0 and om^1
cond=[]
K=sp.Symbol('K')
for e in eqs:
    p=sp.Poly(sp.expand(sp.expand(e)*t**6),t,k,om); d={}
    mk=min(m[1] for m in p.monoms())
    for (i,j,l),co in p.terms():
        if l<=1: d.setdefault((j,l,i),0); d[(j,l,i)]+=co
    ks=sorted({j for j,l,i in d if sp.simplify(d[(j,l,i)])!=0})
    if ks:
        # lowest k order only
        cond+= [v for (j,l,i),v in d.items() if j==ks[0]]
cond=[sp.expand(v) for v in cond if sp.expand(v)!=0]
sol=sp.solve(cond,un,dict=True); print('solutions:',len(sol),' unknown left:',set().union(*[v.free_symbols for v in sol[0].values()])-{c,R,Rb})
for v in un:
    if v in sol[0]: print(f'  {v} = {sp.factor(sol[0][v])}   [c=1: {sp.factor(sol[0][v].subs(c,1))}]')
