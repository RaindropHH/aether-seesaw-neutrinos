"""Regular adiabatic mode, synchronous/CDM gauge, radiation era with first matter correction. Solve series; w->0 (p>>m'/delta), c14->0.
a=sqrt(rr/g)*t*(1+om t/4), rho_m/rho_r=om t(1+om t/4), om=a rho_m/sqrt(g rho_r) (rho in CLASS units 8piG/3)."""
import sympy as sp
t,k,om,g,Rn,Rb,z=sp.symbols('t k omega g R_nu R_b z',positive=True)   # Rb=rho_b/rho_m
c2=sp.Rational(2,3)*(g-1); K=k*t
n=['h','e','dg','tg','dn','tn','sn','l3','u']; S={}
for s in n: S[s]=sp.symbols(f'{s}0 {s}1')
P=dict(h=K**2,dg=K**2,tg=k*K**3,dn=K**2,tn=k*K**3,sn=K**2,l3=K**3,u=k*K**3)
V={s:P[s]*(S[s][0]+S[s][1]*om*t) for s in P}; V['e']=1+K**2*(S['e'][0]+S['e'][1]*om*t)
a=t*(1+om*t/4); H=sp.diff(a,t)/a; ym=om*t*(1+om*t/4)
Hr=1/(a**4)*t**0                 # calH^2 a^-2 ... a^2 rho_r/g = 1/a^2 in these units (a=t(1+..), rho_r=g/a^4)
xr=g/a**2                        # a^2 rho_r
h,e,dg,tg,dn,tn,sn,l3,u=[V[s] for s in n]
assert sp.series(H**2-(xr/g)*(1+ym),t,0,1).removeO().simplify()==0
R=sp.Rational; hp=sp.diff(h,t); ed=sp.diff(e,t)
rb=Rb*ym
E=[ (-2*k**2*e+g*H*hp+3*c2*H*u-3*xr*((1-Rn)*dg+Rn*dn+ym*(-h/2)),0),
    (2*k**2*ed-c2*k**2*(hp/2+u)-3*xr*(R(4,3)*(1-Rn)*tg+R(4,3)*Rn*tn+rb*tg),1),
    (c2*(k**2+3*(H**2-sp.diff(H,t)))*u+c2*k**2*hp/2,1),
    (sp.diff(dg,t)+R(4,3)*tg+R(2,3)*hp,1),(sp.diff(dn,t)+R(4,3)*tn+R(2,3)*hp,1),
    ((R(4,3)*(1-Rn)+rb)*sp.diff(tg,t)+H*rb*tg-k**2*(1-Rn)*dg/3,2),
    (sp.diff(tn,t)-k**2*(dn/4-sn),2),
    (2*sp.diff(sn,t)-R(8,15)*tn+R(3,5)*k*l3-R(4,15)*hp-R(8,5)*ed,1),
    (sp.diff(l3,t)-k/7*(3*2*sn),2)]
eqs=[]
for x,o in E:
    for j in (0,1): eqs.append(sp.simplify(sp.series(sp.together(x),t,0,o+2).removeO().coeff(t,o+j)/ (om**j)))
# gradient-suppressed terms (extra k^2) appear at higher order in t; keep only equations' leading powers
un=[c for s in n for c in S[s]]
eqs=[sp.expand(x) for x in eqs]
sol=sp.solve(eqs,un,dict=True)[0]
for s in n: print(s,'0:',sp.factor(sol[S[s][0]]),'   1:',sp.factor(sol[S[s][1]]))
f=sol[S['e'][0]]; assert sp.simplify(f+(15-10*g+4*g*Rn)/(12*g*(15+4*g*Rn)))==0; print('eta0 coefficient matches the hand formula')
G={g:1}; cl=-(5+4*Rn)/(12*(15+4*Rn)); print('GR limit eta:',sp.simplify(f.subs(G)-cl)==0)
cl1=(16*Rn**2+280*Rn+325)/(120*(15+4*Rn)*(2*Rn+15)); print('GR limit, omega*tau term vs CLASS perturbations.c formula:',sp.simplify(sol[S['e'][1]].subs(G)-cl1)==0, sp.simplify(sol[S['e'][1]].subs(G)/cl1))
print('GR h1/h0',sp.simplify((sol[S['h'][1]]/sol[S['h'][0]]).subs(G)),' (CLASS: -1/5)'); print('GR tg1/tg0',sp.factor((sol[S['tg'][1]]/sol[S['tg'][0]]).subs(G)))
# traceless equation as an independent check
al=hp+6*ed; tl=sp.diff(al,t)+2*H*al-2*k**2*e+9*xr*R(4,3)*Rn*sn
r=sp.series(tl.subs(sol),t,0,2).removeO(); print('traceless eq satisfied at both orders:',sp.simplify(r)==0)
