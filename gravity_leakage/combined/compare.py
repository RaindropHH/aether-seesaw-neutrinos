"""Step 1. Exact term-by-term comparison of calc_covariant and calc_physical (read-only use of their files).
Dictionary: t_phys(y)=2 I_cov(w=i y) (speed^2 against speed), xi_phys=-xi_cov, S-F = H-f, V-F = -(f-gamma)."""
import sys,os,pickle,random,re,sympy as sp
H=os.path.dirname(os.path.abspath(__file__)); C=H+'/../calc_covariant'; P=H+'/../calc_physical'
sys.dont_write_bytecode=True; sys.path.insert(0,C); os.chdir(C)
import integrand as ic
os.chdir(H)
T=pickle.load(open(P+'/traces.pkl','rb')); sy={s.name:s for v in T.values() for s in v.free_symbols}
y=sy['y']; xp=sy['xi']; random.seed(11); r=lambda a,b:sp.Rational(random.randint(1,a),random.randint(b,2*b))
print('== 1. quadratic integrand, GENERAL c1..c4 (6 random rational points, all frequencies, all xi)')
for n in range(6):
    v={'c1':r(9,31),'c2':r(9,31),'c3':-r(9,31),'c4':r(9,31)}
    if n==4: v=dict(c1=sp.Rational(3,10**7),c2=sp.Rational(28,10**5),c3=-sp.Rational(3,10**7),c4=-sp.Rational(1,10**7))   # benchmark A, c14=2e-7
    if n==5: v=dict(c1=sp.Rational(1,10**3),c2=sp.Rational(24,10**4),c3=-sp.Rational(1,10**3)+sp.Rational(1,10**9),c4=-sp.Rational(1,10**3)+sp.Rational(2,10**7))
    G={ic.g0:1+r(5,7),ic.g1:1+r(5,7),ic.be:r(5,7)}
    d=ic.diffs({ic.c1:v['c1'],ic.c2:v['c2'],ic.c3:v['c3'],ic.c4:v['c4'],**G},('v2',))
    sub={sy['c1']:v['c1'],sy['c2']:v['c2'],sy['c13']:v['c1']+v['c3'],sy['c14']:v['c1']+v['c4']}
    ph={k:sum(T[k,a] for a in '210').subs(sub) for k in ('SF','VF')}
    w=lambda e:sp.sympify(e).subs(ic.w,sp.I*y)
    VF=sp.simplify(sp.cancel(sp.together(ph['VF']+2*w(d['f','v2'][0]))))
    cov=sum(w(c)*(-xp)**k for k,c in enumerate(d['H','v2']))-w(d['f','v2'][0])
    SF=sp.simplify(sp.cancel(sp.together(sp.expand(ph['SF']-2*cov))))
    print('  ',{k:str(a) for k,a in v.items()},' V-F difference:',VF,'  S-F difference:',SF,flush=True)
print('== 2. logarithms (c13=0), closed forms: L_cov = c2/(s^2(2+3c2)) X_phys/(2 pi)')
O=pickle.load(open(C+'/closed.pkl','rb')); s=sp.symbols('s',positive=True); cc=sp.symbols('c2',positive=True)
X={}
for A in 'SFV':
    for l in open(P+f'/log_{A}.out'):
        m=re.match(r'\s+p\^(\d) m\^(\d) xi\^(\d): (.*?)\s+s->oo',l)
        if m: X[A,int(m[1]),int(m[3])]=sp.sympify(m[4],locals={'s':s})
f=lambda x:sp.sympify(x)*cc/(s**2*(2+3*cc))/(2*sp.pi)
for A,a in (('S','H'),('F','f')):
    for n in range(3 if A=='S' else 1):
        print('  ',A,'xi^%d'%n,'m^2 log:',sp.simplify(f(X[A,2,n])*(-1)**n-O[a,n,'m2']),
              '  p^2 log minus photon:',sp.simplify(f(X[A,4,n]-(X['V',4,0] if n==0 else 0))*(-1)**n-O[a,n,'e2']))
print('== 3. closed quadratic coefficients: Dc^2 = L^2/(8pi^3M^2) c14/(2-c14) J  against  dv = L^2/(16pi^2M^2) A')
J={k:pickle.load(open(P+f'/J_{k}.pkl','rb')) for k in ('SF','VF')}; sub=lambda e:sp.sympify(e).subs({q:{'s':s,'xi':xp,'c2':cc}[q.name] for q in sp.sympify(e).free_symbols})
for i,t in enumerate('AB'):
    z=cc/(s**2*(2+3*cc))/sp.pi
    print('  ','O(4)' if t=='A' else '|k|<L',' V-F:',sp.simplify(z*sub(J['VF'][i])+O['f',0,t]),' S-F:',sp.simplify(sp.expand(sp.together(z*sub(J['SF'][i])-(sum(O['H',n,t]*(-xp)**n for n in range(3))-O['f',0,t])))))
