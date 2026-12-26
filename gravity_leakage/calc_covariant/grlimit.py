import pickle,sympy as sp
c2,c14,w,r,e=sp.symbols('c2 c14 w r e'); k4,q=sp.symbols('k4 q',positive=True)
for m in ('v2','m2','e2'):
    d=pickle.load(open(f'integrand_{m}.pkl','rb'))
    for k in d:
        for n,f in enumerate(d[k]):
            g=sp.factor(sp.limit(sp.cancel(f.subs({c2:e*r,c14:e})),e,0)) if f!=0 else 0
            # O(4) average: w^2=-X/(1-X), X=cos^2, multiply q-power: homogeneous degree -2 or -4
            deg=2 if m=='v2' else 4
            th=sp.symbols('th'); F=sp.simplify((g.subs(w,sp.I*sp.cot(th)) if g!=0 else 0))
            a=sp.integrate(sp.simplify(F/sp.sin(th)**deg*sp.sin(th)**2),(th,0,sp.pi)) if g!=0 else 0
            print(m,k[0],'xi^%d'%n,'GR limit:',g,'  O(4) average:',sp.simplify(a),flush=True)
