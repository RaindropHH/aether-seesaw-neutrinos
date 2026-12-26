"""Symbolic check of every step of the hand derivation printed in gravity_leakage.tex (Secs. 3-6). c13=0. Own code, imports nothing from the other steps."""
import sympy as sp
w,k,c14,c2,a,b,z,h00,h0z,his=sp.symbols('omega k c14 c2 a theta W h00 h0z hii',positive=True); y,s,xi,p,E=sp.symbols('y s xi p E',positive=True); R=sp.Rational; I=sp.I; oo=sp.oo
print('== 1. integrate out the longitudinal aether')
af=-I*w*z-I*k*h00/2; th=-I*k*z+I*k*h0z+I*w*his/2
N=sp.expand(k*af-w*th); print(' k a - w theta =',sp.factor(N),' (no W left)')
A,T=sp.symbols('A T'); rho=sp.symbols('rho')       # extremise c14 A^2-c2 T^2 with kA-wT=rho
Ts=(k*A-rho)/w; sol=sp.solve(sp.diff(c14*A**2-c2*Ts**2,A),A)[0]; val=sp.factor(sp.simplify((c14*A**2-c2*Ts**2).subs(A,sol))); print(' extremum of c14|a|^2-c2|theta|^2 =',val)
print('== 2. exact resummed propagator')
G=c14*c2/(c2*k**2-c14*w**2); kap=-1; rd=(k**2+3*w**2)/2
D=sp.factor(sp.simplify(-G*kap**2/(1+G*kap*rd))); target=-(2*c14/(2-c14))/k**2*s**2/(s**2-w**2/k**2)
print(' Delta K^-1 =',D,'; minus closed form:',sp.simplify(D-target.subs(s,sp.sqrt(c2*(2-c14)/(c14*(2+3*c2))))))
# de Donder response of GR to a source of R00, and gauge transformation to diag(1,1,1,1)
eta=sp.diag(1,-1,-1,-1); r=sp.zeros(4); r[0,0]=k**2/2; r[0,3]=r[3,0]=w*k/2; r[1,1]=r[2,2]=r[3,3]=w**2/2     # S=(M^2/2) h K h, so K_GR^-1=(4/K2)(1-eta eta/2); rho=r^{mn}h_mn (upper)
rl=eta*r*eta; K2=w**2-k**2; hr=((4/K2)*(rl-eta*(eta*rl).trace()/2)).applyfunc(sp.simplify)
kl=sp.Matrix([w,0,0,-k]); x0,x3=sp.symbols('x0 x3'); xl=sp.Matrix([x0,0,0,x3]); eq=hr+kl*xl.T+xl*kl.T+sp.eye(4); so=sp.solve([eq[0,0],eq[0,3]],[x0,x3],dict=True)[0]
print(' K_GR^-1 r + diag(1,1,1,1) after a gauge transformation:',eq.subs(so).applyfunc(sp.simplify).tolist(),' conservation k_m r^mn:',list((kl.T*r).applyfunc(sp.simplify)))
print('== 3. photon, fermion, scalar in g00=1+phi, gij=-(1-phi); second order, <phi phi>=1, angular average, even in omega')
c,W=sp.symbols('c W',real=True); q2=1+2*p*c+p**2
av=lambda e:sp.integrate(sp.expand(e),(c,-1,1))/2
V=R(1,2)-R(2,3)/(1+y**2)
F=R(1,2)-1/(1+y**2)+y**2/(3*(1+y**2)**2)
# independent: energy denominator form <V (E+iW-sigma.Q)^-1 V> , projected on sigma.p=p: trace with (1+sigma.p/p)/2, V=sigma.(p+Q)/2
Z=p+I*W; tr=((p**2+q2)*Z+(p**2+q2)*(p+c)+2*p*Z*(p+c)+2*p*q2)/4/(Z**2-q2)     # referee's form
d1=sp.simplify(sp.diff(tr,p).subs(p,0)); num=sp.expand(sp.simplify(d1*(1+W**2)**2)); num=(num+num.subs(W,-W))/2; Fn=R(1,2)+sp.simplify(av(num)/(1+W**2)**2).subs(W,y)
print(' fermion by hand minus trace form:',sp.simplify(F-Fn)); VF=sp.factor(sp.simplify(V-F)); print(' V-F =',VF)
k2=-W**2-1; R1=(-W**2+1)-k2*(1-3)     # linear Ricci scalar of phi*diag(1,1,1,1), up to the sign fixed by xi=1/6 conformal
vert=-2*p*Z-xi*R1; M=R(3,2)*p**2+R(1,2)*p**2-vert**2/(Z**2-q2); M2=sp.simplify(sp.diff(M,p,2).subs(p,0)/2)
num=sp.expand(sp.simplify(M2*(1+W**2)**3)); num=(num+num.subs(W,-W))/2; S=sp.simplify(-av(num)/(1+W**2)**3/2).subs(W,y)
SF=sp.factor(sp.simplify(S-F)); Cl=(3*y**6+y**4-5*y**2-3-12*xi*(3*y**6+y**4-3*y**2-1)+4*xi**2*(27*y**6+9*y**4-3*y**2-1))/(6*(1+y**2)**3)
print(' S-F minus formula of the text:',sp.simplify(SF-Cl))
print('== 4. integrals: k = (2c14/(2-c14)) (2/pi) Int dy s^2/(s^2+y^2) g(y) [1/(1+y^2)]')
def J(e,o4): return sp.simplify(2*sp.integrate(sp.apart(sp.together(e*s**2/(s**2+y**2)/((1+y**2) if o4 else 1)),y),(y,0,oo))*2/sp.pi)
cf={('VF',1):s*(3*s**2+9*s+8)/(12*(1+s)**3),('VF',0):s*(s+2)/(3*(1+s)**2),('SF',1):-s*(s**2+15*s+12)/(12*(1+s)**3),('SF',0):s*(3*s**2-s-3)/(3*(1+s)**2)}
for nm,e in (('VF',VF),('SF',SF.subs(xi,0))):
    for o in (1,0): j=J(e,o); print(' ',nm,'O4' if o else '|k|','J/2 =',sp.factor(j/2),' minus text:',sp.simplify(j-cf[nm,o]),' s->oo:',sp.limit(j/(s if (nm,o)==('SF',0) else 1),s,oo))
print(' |k| cut-off, S-F, coefficient of s for general xi:',sp.factor(sp.limit(sp.simplify(J(SF,0)/s),s,oo)))
print('== 5. Einstein part: zero for O(4), eta/24 with a tilted cut-off cone w^2+(1+eta)k^2<L^2')
et=sp.symbols('eta',positive=True); g=(3*y**2-1)/(1+y**2)**2
print(' Int g/(1+y^2) =',sp.integrate(g/(1+y**2),(y,-oo,oo)),'; Int g =',sp.integrate(g,(y,-oo,oo)),'; d/deta Int g/(1+eta+y^2) =',sp.integrate(-g/(1+y**2)**2,(y,-oo,oo)),' -> k = (2/pi) x that x (5/6 or 1/6):',sp.integrate(-g/(1+y**2)**2,(y,-oo,oo))*2/sp.pi*R(5,6),sp.integrate(-g/(1+y**2)**2,(y,-oo,oo))*2/sp.pi*R(1,6),' and full |k| cut:',sp.integrate(g,(y,-oo,oo))*2/sp.pi*R(5,6),sp.integrate(g,(y,-oo,oo))*2/sp.pi*R(1,6))
print('== 6. aether loop kinetic term, wave-number cut-off, from the pair amplitudes of the text')
l,t=sp.symbols('l t',positive=True); LL,LT,TT2=R(2,15),R(1,5),R(7,15)
kin=4*(R(9,4)*LL/(2*l)+(TT2-LL/2)/(2*t)+2*LT*l/(t*(l+t))); grad=-2*(l/6-2*t/3)
print(' k13 =',sp.simplify(grad-kin-(-l/3+4*t/3-3/(5*l)-12/(5*t)+8/(5*(l+t)))),'(difference from the text)')
# angular averages, traceless symmetric B
import itertools
B1,B2,B3=sp.symbols('B1:4'); th_,ph=sp.symbols('theta phi'); n=sp.Matrix([sp.sin(th_)*sp.cos(ph),sp.sin(th_)*sp.sin(ph),sp.cos(th_)]); Bm=sp.diag(B1,B2,-B1-B2)
an=lambda e:sp.simplify(sp.integrate(sp.integrate(sp.expand(e)*sp.sin(th_),(th_,0,sp.pi)),(ph,0,2*sp.pi))/(4*sp.pi)); bl=(n.T*Bm*n)[0]; t2=(Bm*Bm).trace()
print(' <BLL^2>/trB^2, <BLT^2>/trB^2 =',sp.simplify(an(bl**2)/t2),sp.simplify(an((n.T*Bm*Bm*n)[0]-bl**2)/t2))
print('== 7. limits: Delta K^-1 at c2->0:',sp.limit(D,c2,0),' c14->0:',sp.limit(D,c14,0))
