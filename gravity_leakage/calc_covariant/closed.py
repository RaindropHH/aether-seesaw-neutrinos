"""Closed-form angular integrals (c13=0). k4=t*q. 
 quadratic, O(4) cut-off f(k_E/Lam):  dv = Lam^2/(16 pi^2 M^2) * A,  A=(2/pi) int dt I(t)/(1+t^2)      [Lam^2 = 2 int k f dk]
 quadratic, spatial cut-off |k|<Lam:  dv = Lam^2/(16 pi^2 M^2) * B,  B=(2/pi) int dt [I(t)-I_GR(t)]
 logs (m2,e2):                        dv = ln(Lam/mu)/(8 pi^2 M^2) * L * (m^2 or p^2), L=(2/pi) int dt I(t)"""
import pickle,sympy as sp
c2,c14,w,s,t,xi,e=sp.symbols('c2 c14 w s t xi e',positive=True)
c2o,c14o,wo=sp.symbols('c2 c14 w')
Dn=-c14*(2+3*c2)*(t**2+s**2)
def res_int(f):
    """(2/pi) int_{-oo}^{oo} f dt, f = N(T)/[(1+T)^n (T+s^2)] or N(T)/(1+T)^n, T=t^2, by partial fractions"""
    T=sp.symbols('T'); f=sp.cancel(f.subs(t,sp.sqrt(T))); S=s**2
    R=sp.cancel(f*(T+S)).subs(T,-S)                      # residue at T=-s^2
    rest=sp.cancel(sp.together(f-R/(T+S))); num,den=sp.fraction(rest)
    y=sp.symbols('y'); r=sp.expand(sp.cancel(rest.subs(T,y-1)))   # Laurent polynomial in y=1+T
    tot=R/s*sp.pi
    for term in sp.Add.make_args(r):
        co,p=term.as_coeff_exponent(y); n=-p; assert n>=1,(term)
        tot+=co*sp.pi*sp.factorial2(2*n-3)/sp.factorial2(2*n-2)
    return sp.factor(sp.cancel(sp.together(2/sp.pi*tot)))
def gr(f):
    r=sp.symbols('r',positive=True); return sp.factor(sp.limit(sp.cancel(f.subs({c2:e*r,c14:e})),e,0))
OUT={}
if __name__=='__main__':
    for m in ('v2','m2','e2'):
        d=pickle.load(open(f'integrand_{m}.pkl','rb'))
        for k in d:
            for n,f in enumerate(d[k]):
                f=f.subs({c2o:c2,c14o:c14,wo:w}); f0=gr(f)
                num,den=sp.fraction(sp.factor(f)); D=3*c14*c2*w**2+c14*c2+2*c14*w**2-2*c2
                # non-GR part, exact
                dI=sp.factor(sp.cancel(sp.together(f-f0)))
                n1=sp.factor(sp.cancel(dI*D))                 # dI = n1/D
                print(f'{m} {k[0]} xi^{n}: I_GR={f0};  (I-I_GR)*D =',n1,flush=True)
                g=(n1.subs(w,sp.I*t))/Dn
                if m=='v2':
                    OUT[k[0],n,'A']=res_int(g/(1+t**2)); OUT[k[0],n,'B']=res_int(g)
                    OUT[k[0],n,'Bgr']=res_int(f0.subs(w,sp.I*t))
                    print('   A=',OUT[k[0],n,'A'],'\n   B=',OUT[k[0],n,'B'],'  B_GR=',OUT[k[0],n,'Bgr'],flush=True)
                else:
                    OUT[k[0],n,m]=res_int(g); print('   L=',OUT[k[0],n,m],flush=True)
    pickle.dump(OUT,open('closed.pkl','wb'))
