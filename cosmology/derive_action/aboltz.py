"""Independent linear Boltzmann solver for the aether-seesaw relics + khronometric gravity (dense, small, for validation).
Units Mpc; rho_c=rho/(3M^2) so calH^2=a^2 sum rho_c/g, g=1+3c2/2. State vector solved with an implicit integrator in x=ln a."""
import os
for v_ in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(v_,'1')
import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson
HERE=os.path.dirname(os.path.abspath(__file__))
H100=1/2997.92458; TG=2.7255; KB=8.617333262e-5; OG=2.4728e-5*(TG/2.7255)**4
T_nu0=(4/11)**(1/3)*TG*KB*(3.044/3)**.25                    # eV; one FD species with this T gives N_eff/3
ONU=OG*7/8*(4/11)**(4/3)*3.044/3
def portal(mu02,d=.01,d21=7.388e-5,d31=2.509e-3): return np.sqrt(d/2*(mu02+d31-np.array([0,d21,d31])))
class Cosmo:
    def __init__(s,h=.68,wb=.0223,wc=.1194,mp=(0,0,0),delta=.01,c2=0.,nq=16,thermo=None):
        s.h,s.wb,s.wc,s.c2,s.d=h,wb,wc,c2,delta; s.g=1+1.5*c2
        mp=np.atleast_1d(np.asarray(mp,float)); s.mp=mp; s.nq=nq
        y,w=np.polynomial.laguerre.laggauss(nq); f=1/(np.exp(y)+1); W=w*np.exp(y)*y**2*f    # int y^2 f0 (...)
        n0=7*np.pi**4/120
        if len(mp)==1: deg=3
        else: deg=1
        s.q=np.tile(y,len(mp)); s.m=np.repeat(mp,nq)/T_nu0; s.w=np.tile(W,len(mp))*deg*ONU/n0   # q, m in units of T_nu0; sum w q -> omega_nu
        s.D=-s.q/(1+np.exp(-s.q)); s.thermo=thermo
        s.oL=s.g*h*h-s.rhosum(1.)[0]
        s._t=None
    @property
    def xg(s): s._bg(); return s._t[0]
    @property
    def taug(s): s._bg(); return s._t[1]
    def _bg(s):
        if s._t is not None: return
        xg=np.linspace(np.log(1e-10),0,40001); hh=np.array([s.calH(np.exp(x_))[0] for x_ in xg])
        s._t=(xg,cumulative_simpson(1/hh,x=xg,initial=0)+1/hh[0])
    def disp(s,a):
        """eps=aE, v, w at the nodes (units T_nu0), no cancellation"""
        p=s.q/a; R=np.sqrt((s.d*p/2)**2+s.m**2); et=np.where(s.m>0,s.m**2/(R+s.d*p/2),0) 
        return s.q-a*et,1+s.d*et/(2*R+1e-300),et**2*(1+s.d/2)/(R*p+1e-300)
    def rel(s,a):
        """relic rho, P, Y, W0 (omega units)"""
        ep,v,w=s.disp(a); r=np.sum(s.w*ep)/a**4; P=np.sum(s.w*s.q*v)/3/a**4
        W0=-np.sum(s.w*s.D*ep*w)/3/a**4; return r,P,W0
    def rhosum(s,a):
        r,P,_=s.rel(a); return r+OG/a**4+(s.wb+s.wc)/a**3,P+OG/3/a**4
    def calH(s,a):
        r,P=s.rhosum(a); r+=s.oL; P-=s.oL; return a*H100*np.sqrt(r/s.g),-1.5*a*a*H100**2*(r+P)/s.g     # calH, calH'-calH^2
    def tau(s,a): return np.interp(np.log(a),s.xg,s.taug)
class Modes:
    """gauge 'S' (CDM frame) or 'N'. c14=0: khronon is an algebraic constraint. relicR=False drops the relic force on u (to show it is needed)."""
    def __init__(s,c,k,gauge='S',c14=0.,lg=12,ln=20,relicR=True,wsrc=True):
        s.c,s.k,s.G,s.c14,s.lg,s.ln,s.relicR,s.wsrc=c,k,gauge,c14,lg,ln,relicR,wsrc
        s.nq=len(c.q); i=0; s.i={}
        for n,m in (('met',1),('dc',1),('tc',1),('db',1),('tb',1),('F',lg+1),('Gp',lg+1),('N',(ln+1)*s.nq),('u',2 if c14>0 else 0)): s.i[n]=i; i+=m
        s.n=i
    def N(s,l): j=s.i['N']+l*s.nq; return slice(j,j+s.nq)
    def rows(s,x):
        """linear functionals of the state: metric derivatives, theta_u, matter sums"""
        c,k,I=s.c,s.k,s.i; a=np.exp(x); H,dH=c.calH(a); K=3*a*a*H100**2; ep,v,w=c.disp(a); r,P,W0=c.rel(a); g,c2=c.g,c.c2
        if not s.wsrc: w=0*w
        z=lambda: np.zeros(s.n)
        dr,Q,S2,Rf,dP=z(),z(),z(),z(),z(); og=OG/a**4; ob=c.wb/a**3; oc=c.wc/a**3
        dr[I['F']]+=og; dP[I['F']]+=og/3; dr[I['db']]+=ob; dr[I['dc']]+=oc
        dr[s.N(0)]+=c.w*ep/a**4; dP[s.N(0)]+=c.w*c.q*v/3/a**4
        Q[I['F']+1]+=4/3*og*.75*k; Q[I['tb']]+=ob; Q[I['tc']]+=oc; Q[s.N(1)]+=k*c.w*c.q/a**4
        S2[I['F']+2]+=4/3*og/2; S2[s.N(2)]+=2/3*c.w*c.q*v/a**4
        cs=s.th(x)[1]; dP[I['db']]+=cs*ob
        Rf[s.N(1)]+=k*c.w*(ep*v-c.q)/a**4                      # flux - momentum in this gauge; full R = Rf + W0*theta_u
        if not s.relicR: Rf*=0; W0=0
        o=dict(a=a,H=H,dH=dH,K=K,ep=ep,v=v,w=w,r=r,P=P,W0=W0,dr=dr,Q=Q,S2=S2,Rf=Rf,dP=dP)
        met=z(); met[I['met']]=1; Dk=c2*(k*k-3*dH)-K*W0        # calH^2-calH'=-dH
        if s.c14>0: th=z(); th[I['u']]=1; thp=z(); thp[I['u']+1]=1
        if s.G=='S':
            r0=2*k*k*met+K*dr
            if s.c14>0: hp=(r0-3*c2*H*th+s.c14*(thp+H*th))/(g*H)
            elif c2>0:
                det=g*H*Dk-3*c2*H*c2*k*k/2; th=(g*H*K*Rf-c2*k*k/2*r0)/det; hp=(Dk*r0-3*c2*H*K*Rf)/det
            else: th=z(); hp=r0/(g*H)
            ed=K*Q/(2*k*k)+c2/2*(hp/2+th); o.update(hp=hp,ed=ed,th=th)
            if s.c14>0: o['thpp']=(K*Rf-Dk*th-c2*k*k*hp/2)/s.c14-2*H*thp-(dH+2*H*H)*th
        else:
            psi=met-1.5*K*S2/k**2
            if c2>0 and s.c14==0:
                det=2*g*Dk-3*c2*c2*k*k; FF=(Dk*K*Q/k**2+c2*K*Rf)/det; th=(2*g*K*Rf+3*c2*K*Q)/det
            else: th=z(); FF=K*Q/k**2/(2*g)
            o.update(psi=psi,phd=FF-H*psi,th=th)
        o['met']=met; return o
    def th(s,x):
        t=s.c.thermo
        if t is None: return 0.,0.
        return np.exp(np.interp(x,t[0],t[1])),np.exp(np.interp(x,t[0],t[2]))
    def A(s,x):
        o=s.rows(x); c,k,I=s.c,s.k,s.i; n=s.n; A=np.zeros((n,n)); H=o['H']; tau=c.tau(o['a']); kd,cs=s.th(x); a=o['a']
        S=s.G=='S'; D=c.D; F,Gp,lg,ln=I['F'],I['Gp'],s.lg,s.ln
        # monopole metric source M0: h'/2 (S) or -3phi' (N): delta' = -(1+w)(theta+M0)
        M0=o['hp']/2 if S else -3*o['phd']; A[I['met']]=o['ed'] if S else o['phd']
        A[I['dc']]=-M0; A[I['dc'],I['tc']]-=1; A[I['tc'],I['tc']]=-H
        A[I['db']]=-M0; A[I['db'],I['tb']]-=1; A[I['tb'],I['tb']]=-H; A[I['tb'],I['db']]+=cs*k*k
        if not S: A[I['tc']]+=k*k*o['psi']; A[I['tb']]+=k*k*o['psi']
        R=4*OG/(3*c.wb*a); A[I['tb'],F+1]+=R*kd*.75*k; A[I['tb'],I['tb']]-=R*kd
        # photons F_l (theta=3k/4 F1, sigma=F2/2)
        A[F]=-4/3*M0; A[F,F+1]-=k
        for l in range(1,lg): A[F+l,F+l-1]+=k*l/(2*l+1); A[F+l,F+l+1]-=k*(l+1)/(2*l+1); A[F+l,F+l]-=kd
        A[F+1,I['tb']]+=kd*4/(3*k)
        if not S: A[F+1]+=4*k/3*o['psi']
        if S: A[F+2]+=4/15*o['hp']+8/5*o['ed']
        A[F+2,F+2]+=kd/10; A[F+2,Gp]+=kd/10; A[F+2,Gp+2]+=kd/10
        A[F+lg,F+lg-1]+=k; A[F+lg,F+lg]-=(lg+1)/tau+kd
        for l in range(lg): 
            if l>0: A[Gp+l,Gp+l-1]+=k*l/(2*l+1)
            A[Gp+l,Gp+l+1]-=k*(l+1)/(2*l+1); A[Gp+l,Gp+l]-=kd
        A[Gp+lg,Gp+lg-1]+=k; A[Gp+lg,Gp+lg]-=(lg+1)/tau+kd
        for l,f in ((0,.5),(2,.1)):
            for j in (F+2,Gp,Gp+2): A[Gp+l,j]+=kd*f
        # relics
        v,w,ep=o['v'],o['w'],o['ep']; nq=s.nq; ii=np.arange(nq)
        for l in range(ln):
            b=I['N']+l*nq
            if l>0: A[b+ii,b-nq+ii]+=k*v*l/(2*l+1)
            A[b+ii,b+nq+ii]-=k*v*(l+1)/(2*l+1)
        b=I['N']+ln*nq; A[b+ii,b-nq+ii]+=k*v; A[b+ii,b+ii]-=(ln+1)/tau
        A[s.N(0)]+=D[:,None]*(M0/3)[None]+(D*w/3)[:,None]*o['th'][None]
        A[s.N(2)]-=(2*D*w/15)[:,None]*o['th'][None]
        if S: A[s.N(2)]-=D[:,None]*(o['hp']/15+2*o['ed']/5)[None]
        else: A[s.N(1)]-=(k*ep/(3*c.q)*D)[:,None]*o['psi'][None]
        if s.c14>0: A[I['u'],I['u']+1]=1; A[I['u']+1]=o['thpp']
        return A/H
    def ic(s,a):
        """leading adiabatic mode, curvature eta0=1, with g (modified G_cosmo)"""
        c,k,I=s.c,s.k,s.i; g=c.g; t=c.tau(a); Rn=3*ONU/(OG+3*ONU); C=1/(2*g); kt=k*t; y=np.zeros(s.n)
        e=-(15-10*g+4*g*Rn)/(6*(15+4*g*Rn))*C; sg=(2/15*C+4*e/5); h=C*kt**2
        eta=1+e*kt**2; dg=-2/3*h; thg=-C*k*kt**3/18; thn=-(C/6+sg)/3*k*kt**3; sn=sg*kt**2; thu=-C*k*kt**3/6
        hp=2*C*k*kt; ed=2*e*k*kt; al=(hp+6*ed)/(2*k*k) if s.G=='N' else 0.; H=c.calH(a)[0]; th=thu
        y[I['met']]=eta if s.G=='S' else eta-H*al
        y[I['dc']]=y[I['db']]=-h/2-3*H*al; y[I['tc']]=al*k*k; y[I['tb']]=thg+al*k*k
        F=I['F']; y[F]=dg-4*H*al; y[F+1]=4/(3*k)*(thg+al*k*k)
        ep=c.disp(a)[0]; D=c.D
        y[s.N(0)]=-dg/4*D+D*H*al; y[s.N(1)]=-ep/(3*c.q*k)*(thn+al*k*k)*D; y[s.N(2)]=-sn/2*D
        if s.c14>0: y[I['u']]=thu; y[I['u']+1]=3*thu/t
        return y
    def run(s,a0=1e-7,a1=1.,xout=None,rtol=1e-6,atol=1e-10,method='BDF',y0=None):
        x0,x1=np.log(a0),np.log(a1); y0=s.ic(a0) if y0 is None else y0
        cache={}
        def J(x,y=None):
            if cache.get('x')!=x: cache['x']=x; cache['A']=s.A(x)
            return cache['A']
        r=solve_ivp(lambda x,y:J(x)@y,(x0,x1),y0,method=method,jac=J,rtol=rtol,atol=atol,t_eval=xout,max_step=.2)
        if not r.success: raise RuntimeError(r.message)
        return r.t,r.y
    def obs(s,xs,ys):
        """gauge-invariant outputs: phi, psi, Weyl, theta_u(N), delta_m(CDM frame)..."""
        out={n:[] for n in ('phi','psi','thuN','thu','hp','dcS')}; k=s.k
        for x,y in zip(xs,ys.T):
            o=s.rows(x); H=o['H']; sh=1.5*o['K']*(o['S2']@y)/k**2
            if s.G=='S': al=(o['hp']@y+6*(o['ed']@y))/(2*k*k); phi=y[0]-H*al; th=o['th']@y; out['hp'].append(o['hp']@y); out['thu'].append(th); thN=th+k*k*al; dc=y[s.i['dc']]
            else: phi=y[0]; thN=o['th']@y; dc=y[s.i['dc']]+3*H*y[s.i['tc']]/k**2
            out['phi'].append(phi); out['psi'].append(phi-sh); out['thuN'].append(thN); out['dcS'].append(dc)
        return {n:np.array(v) for n,v in out.items() if v}
def s_to_n(ms,mn,x,y):
    """exact gauge map of a synchronous state (c14=0) to a Newtonian one: tau_N=tau_S-alpha, chi_N=chi_S+alpha"""
    o=ms.rows(x); k=ms.k; H=o['H']; al=(o['hp']@y+6*(o['ed']@y))/(2*k*k); z=y.copy(); I=ms.i; D=ms.c.D
    z[I['met']]-=H*al; z[I['dc']]-=3*H*al; z[I['db']]-=3*H*al; z[I['tc']]+=k*k*al; z[I['tb']]+=k*k*al
    z[I['F']]-=4*H*al; z[I['F']+1]+=4*k*al/3; z[ms.N(0)]+=D*H*al; z[ms.N(1)]-=k*al*o['ep']/(3*ms.c.q)*D
    return z
def residuals(m,x,y,e=3e-4):
    """sync gauge, ARBITRARY state y: relative residuals of the trace and traceless equations (not used in the evolution), and of the relic continuity eq."""
    k=m.k; c=m.c
    def st(sg): # 4th order Taylor propagation of y
        z=y.copy(); n=8; hh=sg*e/n
        for j in range(n):
            xx=x+j*hh; k1=m.A(xx)@z; k2=m.A(xx+hh/2)@(z+hh/2*k1); k3=m.A(xx+hh/2)@(z+hh/2*k2); k4=m.A(xx+hh)@(z+hh*k3); z=z+hh/6*(k1+2*k2+2*k3+k4)
        return z
    yp,ym=st(1),st(-1); o,p,q=m.rows(x),m.rows(x+e),m.rows(x-e); H,K=o['H'],o['K']
    d=lambda n:H*(p[n]@yp-q[n]@ym)/(2*e)
    hp,ed,th=o['hp']@y,o['ed']@y,o['th']@y; g,c2=c.g,c.c2; eta=y[0]
    T1=[d('hp')+6*d('ed'),2*H*(hp+6*ed),-2*k*k*eta,3*K*(o['S2']@y)]
    T2=[g*(d('hp')+2*H*hp),-2*k*k*eta,3*c2*(d('th')+2*H*th),3*K*(o['dP']@y)]
    rel=lambda T:abs(sum(T))/max(abs(np.array(T)))
    return rel(T1),rel(T2)
