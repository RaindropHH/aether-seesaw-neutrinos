"""Step 1. Term-by-term comparison of derivation 1 (derive_covariant/mini.py) and derivation 2 (derive_action/aboltz.py):
same parameters, same momentum nodes, same RANDOM state vector -> compare every metric, khronon and relic right-hand side. Plus initial-condition series."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,os; os.environ['OMP_NUM_THREADS']='1'
F=CROOT+'/'; sys.path[:0]=[F+'derive_covariant',F+'derive_action']
import numpy as np, mini, aboltz as ab
rng=np.random.default_rng(1); h,wb,wc=.68,.0223,.1194; mp=ab.portal(.1); rel=lambda a,b: np.max(abs(a-b))/max(np.max(abs(a)),1e-300)
worst={}
def rec(n,a,b): worst[n]=max(worst.get(n,0),rel(np.asarray(a,float),np.asarray(b,float)))
for c2,c14 in ((3e-3,0.),(2.5e-3,0.),(3e-2,0.),(3e-3,2e-7),(3e-3,1e-3)):
    A=ab.Cosmo(h,wb,wc,mp,c2=c2,nq=12); M=mini.Cosmo(tuple(mp),c2=c2,c14=c14,h=h,wb=wb,wc=wc,nq=12,lnu=6,lg=6)
    k100=(1/2997.92458)**2                                   # force identical constants and nodes
    M.rg=ab.OG*k100; M.q=A.q[:12]; M.dl=A.D[:12]; M.w=A.w[:12]*k100; M.wt=np.ones(3); M.Tnu=ab.T_nu0; M.rL=M.c*M.H0**2-M.rg-M.rb-M.rc-M.nu(1.)[0]
    for a in (1e-7,1e-5,1e-3,1/265,.03,.5,1.):
        H,hd,W,r,P=M.bg(a); H2,dH=A.calH(a); r2,P2,W2=A.rel(a); rec('calH',H,H2); rec("calH^2-calH'",a*a*hd,-dH); rec('rho_nu',r,r2*k100); rec('P_nu',P,P2*k100); rec('W',W,W2*k100)
        e,de,Gp=M.disp(a); ep,v,w=A.disp(a); rec('eps',e.ravel(),ep); rec('v=e_p',de.ravel(),v); rec('G/p=w',Gp.ravel(),w)
        for k in (1e-4,1e-3,1e-2,.1):
            for g in ('S' if c14>0 else 'SN'):   # aboltz.py has no finite-c14 Newtonian branch
                m2=ab.Modes(A,k,g,c14=c14,lg=6,ln=6); I=m2.i; C=M; s=object.__new__(mini.Run); s.C,s.k,s.g=C,k,g; s.fin=c14>0; s.nc=3; s.iu=5 if s.fin else 3; s.ig=s.iu; s.inu=s.ig+7; n=s.inu+3*12*7; s.ib=n; s.ic_=n+1; s.n=n+1+(g=='N'); s.taui=lambda N,a=a: A.tau(a)
                H=A.calH(a)[0]
                for _ in range(3):
                    z=rng.normal(size=6); Fg=rng.normal(size=7); Ps=rng.normal(size=(3,12,7)); y1=np.zeros(s.n); y2=np.zeros(m2.n)
                    tc=z[2] if g=='N' else 0.; tu,tup=z[4]*k,z[5]*k*H
                    y1[0]=y2[0]=z[0]; y1[1]=y2[I['dc']]=z[1]; y1[2]=y2[I['db']]=z[3]; y1[s.ib]=y2[I['tb']]=k*rng.normal()
                    if g=='N': y1[s.ic_]=y2[I['tc']]=tc
                    y1[s.ig:s.ig+7]=y2[I['F']:I['F']+7]=Fg; y1[s.inu:s.inu+252]=Ps.ravel(); y2[I['N']:I['N']+252]=Ps.reshape(36,7).T.ravel()
                    if s.fin:   # y1[4]=A of eq.4: theta'+H theta (-k^2 psi in N)
                        y2[I['u']]=tu; y2[I['u']+1]=tup; o=m2.rows(np.log(a)); y1[3]=tu; y1[4]=tup+H*tu-(k*k*(o['psi']@y2) if g=='N' else 0)
                    f=s.fields(a,y1[:,None]); o=m2.rows(np.log(a)); q=lambda n:o[n]@y2; t=('c14=0 ' if c14==0 else 'c14>0 ')+g+' '
                    rec(t+'theta_u',f['tu'],q('th')); 
                    if g=='S': rec(t+"h'",2*f['X'],q('hp')); rec(t+"eta'",f['ep'],q('ed'))
                    else: rec(t+"phi'",f['pp'],q('phd')); rec(t+'psi',f['psi'],q('psi'))
                    d1=s.rhs(np.log(a),y1[:,None])[:,0]; d2=m2.A(np.log(a))@y2; P1=d1[s.inu:s.inu+252].reshape(36,7); P2_=d2[I['N']:I['N']+252].reshape(7,36).T; rec(t+"Psi_l'",P1,P2_)
                    if s.fin: dH=A.calH(a)[1]; rec(t+"theta_u''",H*d1[4],H*d2[I['u']+1]+H*tup+(dH+H*H)*tu)   # A'=theta''+H theta'+H' theta
for n,v in worst.items(): print(f'{n:28s} max rel diff {v:.2e}  {"OK" if v<1e-7 else "DIFF"}')
import sympy as S
g,R,y,Rb=S.symbols('g R y Rb',positive=True); D1,D2=15+4*R*g,15+2*R*g
one={'h':(1-y/5)/(2*g),'eta':-(15-10*g+4*R*g)/(12*g*D1)+y*(16*R**2*g**2+100*R*g**2+180*R*g-125*g+450)/(120*g*D1*D2),'thg':-(1-S.Rational(3,20)*y*(1-R+5*Rb)/(1-R))/(36*g),
 'thn':-(15+8*g+4*R*g)/(36*g*D1)+y*(8*R**2*g**2-40*R*g**2+90*R*g+50*g+225)/(240*g*D1*D2),'sig':2/(3*D1)+y*(4*R*g-5)/(6*D1*D2),'thu':-(1-S.Rational(11,20)*y)/(12*g)}
two={'h':(1-y/5)/(2*g),'eta':-(15-10*g+4*g*R)/(12*g*(15+4*g*R))+y*(16*g**2*R**2+100*g**2*R+180*g*R-125*g+450)/(120*g*(15+2*g*R)*(15+4*g*R)),'thg':-(1-3*y*(1-R+5*Rb)/(20*(1-R)))/(36*g),
 'thn':-(4*g*R+8*g+15)/(36*g*(15+4*g*R))+y*(8*g**2*R**2-40*g**2*R+90*g*R+50*g+225)/(240*g*(15+2*g*R)*(15+4*g*R)),'sig':2/(3*(15+4*g*R))+y*(4*g*R-5)/(6*(15+2*g*R)*(15+4*g*R)),'thu':-(1-11*y/20)/(12*g)}
cl={'eta':-(5+4*R-(16*R**2+280*R+325)/10/(2*R+15)*y)/12/(15+4*R),'thg':-(1-3*(1+5*Rb-R)/20/(1-R)*y)/36,'thn':-(4*R+23-3*(8*R**2+50*R+275)/20/(2*R+15)*y)/36/(4*R+15),'sig':S.Integer(2)/(45+12*R)*(1+(4*R-5)/4/(2*R+15)*y)}
for n in one: print('IC',n,'D1-D2 =',S.simplify(one[n]-two[n]),'| g=1 minus CLASS =',S.simplify(one[n].subs(g,1)-cl[n]) if n in cl else '-')

k,H,Hp,c2_,c14_,th,thp,thpp,ph1,ps,psp,Wt,Sr=S.symbols("k H Hp c2 c14 th thp thpp ph1 ps psp Wt Sr")   # Newtonian khronon equation, finite c14, text forms (Wt=a^2W/M^2, Sr=a^2 k S1/M^2)
A_=thp+H*th-k**2*ps; Ap=thpp+H*thp+Hp*th-k**2*psp
e1=c14_*(Ap+H*A_)+c2_*(k**2*(th-3*ph1-3*H*ps)+3*(H**2-Hp)*th)-(Wt*th-Sr)
e2=c14_*(thpp+2*H*thp+(Hp+H**2)*th-k**2*(psp+H*ps))+c2_*(k**2+3*(H**2-Hp))*th-3*c2_*k**2*(ph1+H*ps)-(-Sr+Wt*th)
print('Newtonian khronon eq at finite c14: D1-D2 =',S.expand(e1-e2))
