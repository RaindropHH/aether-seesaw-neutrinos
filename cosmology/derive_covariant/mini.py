"""Reference linear Boltzmann solver for the aether seesaw (validation only: no polarisation, tabulated recombination, no reionisation).
rho_hat=rho/(3M^2) in Mpc^-2 with M the bare reduced Planck mass. Sum rho_hat = c H^2, c=1+3c2/2. See equations.md."""
import numpy as np
from scipy.integrate import solve_ivp, quad
HBARC_EVMPC=1.973269804e-7/3.0856775814913673e22; KB=8.617333262e-5; import os; XE=dict(np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),'xe.npz')))
def mp_bench(delta,mu02,d21=7.388e-5,d31=2.509e-3): return np.sqrt(np.maximum(delta/2*(mu02+d31-np.array([0,d21,d31])),0))
class Cosmo:
    def __init__(s,mp=(),wt=None,delta=.01,c2=0.,c14=0.,h=.677,wb=.0224,wc=.12,Tg=2.7255,Neff=3.044,nq=16,lnu=17,lg=12,xmax=20.,frozen=False,nou=False):
        s.c2,s.c14,s.c=c2,c14,1+1.5*c2; s.delta=delta; s.lnu,s.lg=lnu,lg; s.nou=nou   # comparison models only: nou=2 aether not sourced by relics; nou=1 also drops the u-force on relics (= naive modified ncdm; gauge dependent)
        s.H0=h/2997.92458; og=2.47282e-5*(Tg/2.7255)**4; k=(1/2997.92458)**2; s.rg,s.rb,s.rc=og*k,wb*k,wc*k
        s.Tnu=(4/11)**(1/3)*Tg*KB*(Neff/3)**.25; s.mp=np.atleast_1d(np.array(mp if len(mp) else [0.])); s.wt=np.array(wt if wt is not None else [3/len(s.mp)]*len(s.mp),float)
        g,w=np.polynomial.legendre.leggauss(nq); s.q=xmax/2*(g+1); w=w*xmax/2; f=1/(np.exp(s.q)+1); s.dl=-s.q*(1-f); I=7*np.pi**4/120
        s.w=w*s.q**2*f/I*og*k*7/8*(Neff/3)*(4/11)**(4/3)                    # sum_q w_q * (a eps/T) = a^4 rho_hat of one species
        s.nq=nq; s.rL=s.c*s.H0**2-s.rg-s.rb-s.rc-s.nu(1.)[0]; s.wY=1-.245
    def disp(s,a):
        """p/T, e/T, de/dp, G/p ; arrays (channel,q) in units of T_nu0/a"""
        q=s.q[None,:]; m=s.mp[:,None]*a/s.Tnu; d=s.delta; R=np.sqrt((d*q/2)**2+m**2); eta=m**2/(d*q/2+R)
        e=q-eta; r=eta*d/2/R; de=1+r                                         # de-1=d/2-(d^2 q/4)/R=d*eta/(2R)
        return e,de,(0*e if s.nou==1 else (eta-e*r)/q)                          # G=q-e*de=eta-e*r
    def nu(s,a):
        e,de,Gp=s.disp(a); w=s.w*s.wt[:,None]; q=s.q; rho=(w*e).sum()/a**4; P=(w*q*de).sum()/3/a**4
        W=-(w*Gp*e*s.dl).sum()/3/a**4; return rho,P,(0*W if s.nou else W)                        # W_hat=W/(3M^2)
    def bg(s,a):
        r,P,W=s.nu(a); rho=s.rg/a**4+(s.rb+s.rc)/a**3+s.rL+r; en=4/3*s.rg/a**4+(s.rb+s.rc)/a**3+r+P
        H=np.sqrt(rho/s.c); return a*H,1.5*en/s.c,W,r,P                      # calH, |Hdot|, W_hat
    def ratio(s,a): _,hd,W,_,_=s.bg(a); return W/hd                          # W/(3M^2|Hdot|): the c2 needed
    def kappa(s,a): return 3.897e-7*(s.rb/(1/2997.92458)**2/.0224)*np.interp(1/a-1,XE['z'],XE['x'])/a**2      # x_e per H, table from CAMB/recfast, standard history
    def tau(s,a): return quad(lambda n: 1/s.bg(np.exp(n))[0],np.log(a)-18,np.log(a),epsabs=0,epsrel=1e-7,limit=200)[0]
class Run:
    def __init__(s,C,k,gauge='S',a0=None,rtol=1e-6,atol=1e-10,a1=1.,ic='ad',seed=0,method='BDF',Neval=None):
        s.C,s.k,s.g=C,k,gauge; C2=C; s.fin=C.c14>0
        if a0 is None:
            a0=1e-6
            while C.tau(a0)*k>.02: a0/=1.5
        s.nc=len(C.mp); s.iu=5 if s.fin else 3; s.ig=s.iu+0; s.inu=s.ig+C.lg+1; s.n=s.inu+s.nc*C.nq*(C.lnu+1)
        y=s.ic(a0) if ic=='ad' else None
        s.y0=y; ev=np.linspace(np.log(a0),np.log(a1),600) if Neval is None else Neval
        s.sol=solve_ivp(lambda N,y: s.rhs(N,y[:,None])[:,0],(np.log(a0),np.log(a1)),y,method=method,jac=lambda N,y: s.rhs(N,np.eye(s.n)),rtol=rtol,atol=atol,t_eval=ev,dense_output=False)
        assert s.sol.success,s.sol.message; s.N,s.y=s.sol.t,s.sol.y
    def ic(s,a):
        C,k=s.C,s.k; t=C.tau(a); H,_,_,rn,_=C.bg(a); rr=C.rg/a**4+rn; R=rn/rr; c=C.c; Rb=C.rb/(C.rb+C.rc); x=k*t; om=(C.rb+C.rc)/a**3/rr/t; o=om*t   # rho_m/rho_r = om t(1+om t/4)
        om=2*(np.sqrt(1+o)-1)/t if True else om; o=om*t
        D1,D2=4*R*c+15,2*R*c+15
        eta=1+x*x*(-(4*R*c-10*c+15)/(12*c*D1)+o*(16*R**2*c**2+100*R*c**2+180*R*c-125*c+450)/(120*c*D1*D2))
        d=x*x/c*(-1/3+o/15); dm=.75*d; sg=x*x*(2/(3*D1)+o*(4*R*c-5)/(6*D1*D2))
        tg=k*x**3/c*(-1/36+o*(R-5*Rb-1)/(240*(R-1))); tn=k*x**3*(-(4*R*c+8*c+15)/(36*c*D1)+o*(8*R**2*c**2-40*R*c**2+90*R*c+50*c+225)/(240*c*D1*D2))
        F3=x**3*(4/(21*D1)+o*(4*R*c-5)/(28*D1*D2)); tu=k*x**3/c*(-1/12+11*o/240)
        y=np.zeros(s.n); y[0]=eta; y[1]=dm; y[2]=dm
        thb=tg; Fg=np.zeros(C.lg+1); Fg[0]=d; Fg[1]=4*tg/(3*k); 
        Ps=np.zeros((s.nc,C.nq,C.lnu+1)); dl=C.dl
        Ps[:,:,0]=-d/4*dl; Ps[:,:,1]=-tn/(3*k)*dl; Ps[:,:,2]=-sg/2*dl; Ps[:,:,3]=-F3/4*dl
        s.thb0=thb; vals=dict(d=d)
        if s.g=='N':
            hp=2*k*k*t/c*(.5-.15*o); 
            hp=k*k*t/c*(1-.3*o); ep=k*k*t*(-(4*R*c-10*c+15)/(6*c*D1)+3*o*(16*R**2*c**2+100*R*c**2+180*R*c-125*c+450)/(120*c*D1*D2))
            al=(hp+6*ep)/(2*k*k); y[0]=eta-H*al; y[1]=dm-3*H*al; y[2]=dm-3*H*al; thb+=k*k*al; Fg[0]-=4*H*al; Fg[1]+=4*k*al/3; tu+=k*k*al
            e,_,_=C.disp(a); Ps[:,:,0]+=dl*H*al; Ps[:,:,1]-=dl*k*al*e/C.q/3; s.thc0=k*k*al
        if s.fin: y[3]=tu; y[4]=(3*tu/t+H*tu) if s.g=='S' else 0.
        y=np.append(y,[thb]+([s.thc0] if s.g=='N' else [])); s.ib=s.n; s.ic_=s.n+1; s.n=len(y)   # theta_b (and theta_cdm in N) at the end
        y[s.ig:s.ig+C.lg+1]=Fg; y[s.inu:s.inu+Ps.size]=Ps.ravel(); return y
    def fields(s,a,y):
        """all metric/aether quantities, y shape (n,m)"""
        C,k=s.C,s.k; H,hd,W,rn,Pn=C.bg(a); a2=a*a; e,de,Gp=C.disp(a); w=(C.w*C.wt[:,None]/a**4)[:,:,None]; m=y.shape[1]; q=C.q[None,:,None]
        Ps=y[s.inu:s.inu+s.nc*C.nq*(C.lnu+1)].reshape(s.nc,C.nq,C.lnu+1,m); F=y[s.ig:s.ig+C.lg+1]; e_,d_,G_=e[:,:,None],de[:,:,None],Gp[:,:,None]
        rg,rb,rc=C.rg/a**4,C.rb/a**3,C.rc/a**3
        r=dict(H=H,hd=hd,a=a,e=e_,de=d_,Gp=G_,Ps=Ps,F=F)
        r['drnu']=(w*e_*Ps[:,:,0]).sum((0,1)); r['dpnu']=(w*q*d_*Ps[:,:,0]).sum((0,1))/3; r['signu']=2/3*(w*q*d_*Ps[:,:,2]).sum((0,1)); r['thnu']=k*(w*q*Ps[:,:,1]).sum((0,1)); S1=(w*q*G_*Ps[:,:,1]).sum((0,1))
        thb=y[s.ib]; thc=y[s.ic_] if s.g=='N' else 0*thb; thg=.75*k*F[1]; r.update(thb=thb,thc=thc,thg=thg,S1=S1)
        r['dr']=dr=rg*F[0]+rb*y[2]+rc*y[1]+r['drnu']; r['th']=th=4/3*rg*thg+rb*thb+rc*thc+r['thnu']; r['dp']=rg*F[0]/3+r['dpnu']; r['sig']=sig=4/3*rg*F[2]/2+r['signu']; c,c2=C.c,C.c2; k2=k*k
        src=-3*a2*k*S1*(0 if C.nou else 1)
        if s.g=='S':
            eta=y[0]
            if s.fin: tu=y[3]; X=(k2*eta+1.5*a2*dr-1.5*c2*H*tu+C.c14/2*y[4])/(H*c)
            elif c2>0:                                        # 2x2 algebraic system for X=h'/2 and theta_u
                A11,A12,b1=H*c,1.5*c2*H,k2*eta+1.5*a2*dr; A21,A22,b2=k2,k2+3*a2*hd-3*a2*W/c2,src/c2; D=A11*A22-A12*A21; X=(b1*A22-A12*b2)/D; tu=(A11*b2-A21*b1)/D
            else: X=(k2*eta+1.5*a2*dr)/H; tu=0*X
            r['Z']=tu+X; r['X']=X; ep=(1.5*a2*th+c2/2*k2*(tu+X))/k2; al=(X+3*ep)/k2; r['ep']=ep; r['al']=al; r['phi']=eta-H*al; r['psi']=r['phi']-4.5*a2*sig/k2
        else:
            phi=y[0]; psi=phi-4.5*a2*sig/k2; b1=1.5*a2*th/k2
            if s.fin: tu=y[3]; Y=(b1+c2/2*tu)/c
            elif c2>0: A11,A12=c,-c2/2; A21,A22,b2=-3*k2,k2+3*a2*hd-3*a2*W/c2,src/c2; D=A11*A22-A12*A21; Y=(b1*A22-A12*b2)/D; tu=(A11*b2-A21*b1)/D
            else: Y=b1; tu=0*Y
            r.update(phi=phi,psi=psi,Y=Y,pp=Y-H*psi,Z=tu-3*Y); r['c00']=(k2*phi+3*H*Y,-1.5*a2*dr+1.5*c2*H*(tu-3*Y))
        r['tu']=tu; r['W']=W; return r
    def rhs(s,N,y):
        C,k=s.C,s.k; a=np.exp(N); r=s.fields(a,y); H,F,Ps,tu=r['H'],r['F'],r['Ps'],r['tu']; d=np.zeros_like(y); kap=C.kappa(a); q=C.q[None,:,None]; dl=C.dl[None,:,None]; n_=C.lnu; L=C.lg
        if s.g=='S': X,ep=r['X'],r['ep']; d[0]=ep; d[1]=-X; d[2]=-r['thb']-X; m0=-X/3; psi=0*X
        else: psi=r['psi']; d[0]=r['pp']; m0=r['pp']; d[1]=-r['thc']+3*m0; d[2]=-r['thb']+3*m0; d[s.ic_]=-H*r['thc']+k*k*psi
        if s.fin:
            d[3]=y[4]-H*tu+k*k*psi; d[4]=-H*y[4]+(-C.c2*(k*k*r['Z']+3*a*a*r['hd']*tu)+3*a*a*(r['W']*tu-(0 if C.nou else k)*r['S1']))/C.c14
        Rb=4*C.rg/(3*C.rb*a); d[s.ib]=-H*r['thb']+k*k*psi+Rb*kap*(r['thg']-r['thb'])
        G=d[s.ig:s.ig+L+1]; G[0]=-k*F[1]+4*m0; G[1]=k/3*(F[0]-2*F[2])+4*k/3*psi+4/(3*k)*kap*(r['thb']-r['thg'])
        for l in range(2,L): G[l]=k/(2*l+1)*(l*F[l-1]-(l+1)*F[l+1])-kap*F[l]*(.9 if l==2 else 1)
        if s.g=='S': G[2]+=8/15*(X+3*ep)
        t=s.taui(N); G[L]=k*F[L-1]-(L+1)/t*F[L]-kap*F[L]
        o=np.zeros_like(Ps); kv=k*r['de']; gt=r['Gp']*tu
        o[:,:,0]=-kv*Ps[:,:,1]; o[:,:,1]=kv/3*(Ps[:,:,0]-2*Ps[:,:,2]); l=np.arange(2,n_)[None,None,:,None]
        o[:,:,2:n_]=kv[:,:,None]/(2*l+1)*(l*Ps[:,:,1:n_-1]-(l+1)*Ps[:,:,3:n_+1]); o[:,:,n_]=kv*Ps[:,:,n_-1]-(n_+1)/t*Ps[:,:,n_]
        o[:,:,0]+=dl*gt/3; o[:,:,2]-=dl*gt*2/15
        if s.g=='S': o[:,:,0]+=dl*X/3; o[:,:,2]-=dl*(2*X+6*ep)/15
        else: o[:,:,0]-=dl*m0; o[:,:,1]-=dl*k*r['e']/q/3*psi
        d[s.inu:s.inu+Ps.size//y.shape[1]]=o.reshape(-1,y.shape[1]); return d/H
    def taui(s,N):
        if not hasattr(s,'_t'):
            n=np.linspace(np.log(1e-9),0.01,3000); g=np.array([1/s.C.bg(np.exp(v))[0] for v in n]); s._n=n; s._t=s.C.tau(1e-9)+np.r_[0,np.cumsum((g[1:]+g[:-1])/2*np.diff(n))]
        return np.interp(N,s._n,s._t)
    def out(s):
        """arrays on the N grid"""
        o={}
        for i,N in enumerate(s.N):
            r=s.fields(np.exp(N),s.y[:,i:i+1])
            for key in ('phi','psi','tu','Z','S1','W','H','hd','dr','th','dp','sig','drnu','thnu','signu')+(('X','ep','al') if s.g=='S' else ()): o.setdefault(key,[]).append(np.squeeze(r[key]))
            if s.g=='N': o.setdefault('c00',[]).append(np.squeeze(r['c00'][0]-r['c00'][1])/np.squeeze(abs(1.5*np.exp(2*N)*r['dr'])+abs(s.k**2*r['phi'])))
        return {k_:np.array(v) for k_,v in o.items()}
