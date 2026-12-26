"""Python driver for nboltz.c (Newtonian gauge, c2/c14 khronometric gravity + aether-seesaw relics). See README.
Closure: omega_X = Omega_X h^2 with G=G_N; H0=67.36 is the TRUE expansion rate today; omega_Lambda = g h^2 - omega_g - omega_b - omega_c - omega_relic(a=1), g=1+3c2/2."""
import os
for v_ in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(v_,'1')
import ctypes as C, numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import spherical_jn
HERE=os.path.dirname(os.path.abspath(__file__)); L=C.CDLL(HERE+'/libnboltz.so'); REF=np.load(HERE+'/out/class_ref.npz')
H100=1/2997.92458; KB=8.617333262e-5; TG=2.7255; NEFF=3.044; TNU=(4/11)**(1/3)*TG*KB*(NEFF/3)**.25
OG=float(REF['bg_rg'][-1])/H100**2; ONU=OG*7/8*(4/11)**(4/3)*NEFF/3          # photon density as in class_ref; ONU per channel
A_S,N_S=2.1e-9,.9649
dp=C.POINTER(C.c_double); P=lambda a:a.ctypes.data_as(dp)
class Cos(C.Structure): _fields_=[('nq',C.c_int),('q',dp),('m',dp),('w',dp),('D',dp)]+[(n,C.c_double) for n in ('de','c2','c14','ob','oc','og','oL')]+[('nx',C.c_int),('x0',C.c_double),('dx',C.c_double),('tau',dp),('kd',dp),('cs',dp)]
L.evolve.restype=C.c_long; L.selftest.restype=C.c_double
cd=C.c_double
def portal(mu02,d=.01,d21=7.388e-5,d31=2.509e-3): return np.sqrt(d/2*(mu02+d31-np.array([0,d21,d31])))
MB=portal(.1); MA=portal(0.)
def peebles(z,Hz,Tb,ob,YHe=.2454):
    """hydrogen x_p(z), RECFAST effective 3-level (fudge 1.125); Hz [1/Mpc] callable; matter temperature Tb(z) callable (reference)"""
    kB=1.380649e-23; h=6.62607015e-34; c=2.99792458e8; me=9.1093837e-31; ev=1.602176634e-19; nH0=ob*1.87834e-26*(1-YHe)/1.673575e-27
    eI=13.598433*ev; e2=eI/4; la=121.56701e-9; L2=8.2245809; E21=h*c/la; mpc=c/3.0856775814913673e22
    def al(T): t=T/1e4; return 1.125*1e-19*4.309*t**-.6166/(1+.6703*t**.5300)
    def f(z,x):
        x=x[0]; T=Tb(z); Tr=TG*(1+z); n=nH0*(1+z)**3; H=Hz(z)*mpc; a=al(T); b=a*(2*np.pi*me*kB*Tr/h**2)**1.5*np.exp(-e2/kB/Tr); K=la**3/(8*np.pi*H); u=1-x
        return [(x*x*n*a-b*u*np.exp(-E21/kB/Tr))*(1+K*L2*n*u)/(H*(1+z)*(1+K*(L2+b)*n*u))]
    T=TG*(1+z[0]); s=(2*np.pi*me*kB*T/h**2)**1.5*np.exp(-eI/kB/T)/(nH0*(1+z[0])**3); x0=2/(1+np.sqrt(1+4/s))
    return solve_ivp(f,(z[0],z[-1]),[x0],method='LSODA',t_eval=z,rtol=1e-9,atol=1e-13).y[0]
_s=lambda z,y:CubicSpline(z[np.r_[True,np.diff(z)>0]],y[np.r_[True,np.diff(z)>0]])
XE0=_s(REF['nr_z'],np.log(REF['nr_xe'])); TB0=_s(REF['nr_z'],REF['nr_Tb']); CB0=_s(REF['th_z'],REF['th_cb2']); ZMAX=REF['nr_z'][-1]
_i=np.searchsorted(REF['th_z'],3000); KN=float(REF['th_kd'][_i]/(REF['th_xe'][_i]*(1+REF['th_z'][_i])**2))
HREF=_s(np.sort(REF['bg_z']),REF['bg_H'][np.argsort(REF['bg_z'])]); ZG=np.linspace(1750,20,3461); _XP0=[None]
class Model:
    def __init__(s,name='GR',m=(0.,),c2=0.,c14=0.,ob=.02237,oc=.12,h=.6736,nq=None,ln=None,lg=20,delta=.01,rec='peebles',tau=.0544,zre=None,mean=False,naive=False):
        m=np.atleast_1d(np.array(m,float)); s.name,s.c2,s.c14,s.g,s.h,s.ob,s.oc,s.rec,s.naive=name,c2,c14,1+1.5*c2,h,ob,oc,rec,naive
        if mean: m=np.array([m.mean()])
        s.m=m; massless=np.all(m==0); s.lg=lg; s.ln=ln or (45 if massless else 26)
        if massless: q=np.array([3.]); w=np.array([3*ONU/3.]); m=np.zeros(1); D=-np.array([4.])       # all momenta equivalent: one node, -D/4=1
        else:
            nq=nq or 24; y,ww=np.polynomial.laguerre.laggauss(nq); f=1/(np.exp(y)+1); W=ww*np.exp(y)*y**2*f; W*=ONU*3/len(m)/(7*np.pi**4/120); D1=-y*(1-f)
            q=np.tile(y,len(m)); w=np.tile(W,len(m)); D=np.tile(D1,len(m)); m=np.repeat(m,nq)/TNU
        s.arr=[np.ascontiguousarray(a) for a in (q,m,w,D)]; s.nq=len(q)
        s.x0,s.dx,s.nx=np.log(1e-10),np.log(1e10)/20000,20003; s.xg=s.x0+s.dx*np.arange(s.nx)
        s.c=Cos(s.nq,*[P(a) for a in s.arr],delta,c2,c14,ob,oc,OG,0.,s.nx,s.x0,s.dx,None,None,None)
        s.c.oL=0.; s.oL=s.g*h*h-s.back(np.zeros(1))['rho'][0]; s.c.oL=s.oL
        b=s.back(s.xg); s.b=b; sp=CubicSpline(s.xg,1/b['H']); s.taug=sp.antiderivative()(s.xg)+1/b['H'][0]; s.t0=np.interp(0,s.xg,s.taug)
        z=np.exp(-s.xg)-1; zc=np.clip(z,0,ZMAX*.999); s.z=z
        lx=XE0(zc); Hz=CubicSpline(-s.xg[::-1],np.log(b['H']*np.exp(-s.xg))[::-1])
        if rec=='peebles':
            if _XP0[0] is None: _XP0[0]=peebles(ZG,HREF,TB0,.02237)
            r=np.log(peebles(ZG,lambda z:np.exp(Hz(np.log1p(z))),TB0,ob)/_XP0[0]); s.rr=r; lx=lx+np.where(z<1750,np.interp(z,ZG[::-1],r[::-1]),0)
        xb=np.exp(lx); fH=.2454/3.9715/(1-.2454); i20=np.argmin(abs(z-50))
        def xe(zr):
            st=max(zr+8*.5,3.5+8*.5); xbs=np.interp(np.log1p(st),-s.xg[::-1],xb[::-1])
            return np.where(z<st,(1+fH-xbs)*(np.tanh(((1+zr)**1.5-np.maximum(1+z,0)**1.5)/(1.5*(1+zr)**.5*.5))+1)/2+xbs+fH*(np.tanh((3.5-z)/.5)+1)/2,xb),st
        def tr(zr):
            x,st=xe(zr); zz=np.linspace(0,st-1e-9,4001); return np.trapezoid(np.interp(np.log1p(zz),-s.xg[::-1],(KN*x*np.exp(-2*s.xg)/b['H'])[::-1])/(1+zz)*(1),zz)
        s.zre=zre if zre else brentq(lambda q:tr(q)-tau,4,14,xtol=1e-6) ; s.xe=xe(s.zre)[0] if tau>0 else xb
        s.kd=KN*s.xe*np.exp(-2*s.xg)
        cb=CB0(zc)*np.where(z>ZMAX*.999,(1+z)/(1+ZMAX*.999),1)
        s.tabs=[s.taug,np.log(s.kd),cb]; s.c.tau,s.c.kd,s.c.cs=[P(a) for a in s.tabs]
        k=CubicSpline(s.xg,s.kd/b['H']).antiderivative(); s.kap=lambda x:k(0)-k(x)
        De=c2*3*(-b['dH'])-b['K']*b['W0']; s.marg=np.min(De[b['H']>0]/(3*c2*(-b['dH']))) if c2>0 else 1.   # k->0 stability margin, must be >0
    def c2crit(s):
        """max_z K W0 /(3(H^2-H')) with g fixed point; returns c2_crit, z"""
        x=s.b['K']*s.b['W0']/(3*-s.b['dH'])/s.g; i=np.argmax(x[s.xg<=0]); lo=x[i-1:i+2]; pk=lo[1]-(lo[2]-lo[0])**2/8/(lo[0]-2*lo[1]+lo[2]); return pk/(1-1.5*pk),np.exp(-s.xg[i])-1
    def back(s,x):
        x=np.ascontiguousarray(x,float); o=np.empty((len(x),6)); L.background(C.byref(s.c),len(x),P(x),P(o)); return dict(H=o[:,0],dH=o[:,1],rho=o[:,2],P=o[:,3],W0=o[:,4],K=o[:,5])
    def x_of_tau(s,t): return CubicSpline(s.taug,s.xg)(t)
    def run(s,k,xo,rtol=1e-8,atol=1e-9,a0=None,flags=0,kt0=1e-3):
        xo=np.ascontiguousarray(xo,float); o=np.empty((len(xo),24)); a0=a0 or min(1e-7,np.exp(np.interp(kt0/k,s.taug,s.xg)))
        n=L.evolve(C.byref(s.c),cd(k),s.lg,s.ln,cd(np.log(a0)),len(xo),P(xo),cd(rtol),cd(atol),flags|int(s.naive),P(o),None)
        if n<0: raise RuntimeError(f'evolve failed {n} {s.name} k={k}')
        s.nst=n; return o
COL=['phi','psi','phid','thu','dc','tc','db','tb','F0','F1','F2','Pi','drn','qn','drho','Q','S','res00','kS1','H','K','W0','Deff','tau']
def gi(o,k,m,x):
    """gauge-invariant dict from raw output (last axis columns): phi, psi, comoving contrasts Delta_i = delta_i+3H theta_i/k^2 (non-relativistic i) and total comoving density"""
    d={n:o[...,i] for i,n in enumerate(COL)}; H=d['H']; ob,oc=m.ob,m.oc
    d['Dc']=d['dc']+3*H*d['tc']/k**2; d['Db']=d['db']+3*H*d['tb']/k**2; d['Dcb']=(oc*d['Dc']+ob*d['Db'])/(oc+ob)   # each in its own rest frame
    d['Dg']=d['F0']+4*H*(.75*k*d['F1'])/k**2; b=m.back(x); a=np.exp(x); rn=b['rho']-(m.oL+OG/a**4+(ob+oc)/a**3); d['rhon']=rn
    Pn=b['P']+m.oL-OG/a**4/3; d['drncom']=d['drn']+3*H*d['qn']/k**2                                      # relic comoving density perturbation (omega units)
    rm=(ob+oc)/a**3; d['Dcb_c']=d['Dcb']; d['Dtot']=(d['drho']+3*H*d['Q']/k**2)/(b['rho']-m.oL)
    d['Dcb_cdm']=(oc*d['dc']+ob*d['db'])/(oc+ob)+3*H*d['tc']/k**2                                             # delta_cb in the CDM frame = synchronous gauge
    d['db_cdm']=d['db']+3*H*d['tc']/k**2; d['thu_c']=d['thu']-d['tc']                                         # synchronous theta_u
    return d
# ---- C_l ----
XJ=None
def taunodes(m):
    t0=m.t0; ts=np.interp(np.log(1/1901.),m.xg,m.taug); e=[ts]
    while e[-1]<t0-1e-9: t=e[-1]; e.append(min(t0,t+(8 if t<420 else min(60,8+.08*(t-420)))))
    e=np.array(e); x,w=np.polynomial.legendre.leggauss(8); t=((e[1:]+e[:-1])/2)[:,None]+np.diff(e)[:,None]/2*x; return t.ravel(),(np.diff(e)[:,None]/2*w).ravel()
def kgrid(kmax=.34): return np.unique(np.r_[np.geomspace(4e-6,1e-3,50)[:-1],np.arange(1e-3,7.95e-3,1e-4),np.arange(8e-3,.0199,3e-4),np.arange(.02,.0998,6e-4),np.arange(.1,kmax,1e-3)])
LL=np.unique(np.r_[2:12,12:30:2,30:60:5,60:200:10,200:2501:25,2500])
_g={}
def _one(k): m,x,kw=_g['m'],_g['x'],_g['kw']; return m.run(k,x,**kw)
def _los(ch): m=_g; S=m['src']; o=[np.empty((len(ch),len(LL))) for _ in range(3)]; A=[np.ascontiguousarray(cs(ch)) for cs in S]; L.los(len(m['t']),P(m['chi']),P(m['wt']),len(ch),P(ch),*[P(a) for a in A],len(LL),m['li'].ctypes.data_as(C.POINTER(C.c_int)),P(m['jt']),C.c_long(m['jt'].shape[1]),cd(m['dxj']),*[P(a) for a in o]); return o
def bessel(xmax,dxj=.08):
    f=os.environ.get('NB_TMP',HERE+'/out')+'/jl.npy'; x=np.arange(0,xmax,dxj)
    if os.path.exists(f):
        j=np.load(f,mmap_mode='r')
        if j.shape[1]>=len(x) and j.shape[0]==len(LL): return np.ascontiguousarray(j),dxj
    x[0]=1e-12; j=np.empty((len(LL),len(x),2))
    for i,l in enumerate(LL): j[i,:,0]=spherical_jn(l,x); j[i,:,1]=spherical_jn(l,x,derivative=True)
    j=np.nan_to_num(j); np.save(f,j); return j,dxj
def cls(m,np_=10,kf_per=10,full=False,**kw):
    """unlensed TT,EE,TE and phi-phi C_l at LL (raw, dimensionless) by line of sight"""
    import multiprocessing as mp
    t,wt=taunodes(m); x=m.x_of_tau(t); ks=kgrid(); _g.update(m=m,x=x,kw=kw)
    with mp.get_context('fork').Pool(np_) as p: O=np.array(p.map(_one,ks[::-1],chunksize=1))[::-1]
    kap=m.kap(x); ek=np.exp(-kap); g=np.interp(x,m.xg,m.kd)*ek; ph,ps,pd,tb,F0,Pi=[O[:,:,COL.index(c)] for c in ('phi','psi','phid','tb','F0','Pi')]
    psd=CubicSpline(t,ps,axis=1)(t,1); chi=m.t0-t
    zs=1088.78; chs=m.t0-np.interp(-np.log(1+zs),m.xg,m.taug); win=np.where(chi<chs,(chs-chi)/(chs*np.maximum(chi,1e-9)),0)
    lk=np.log(ks); S=[g*(F0/4+ps)+ek*(pd+psd),g*tb/ks[:,None],g*Pi/8,g*Pi*3/16,-(ph+ps)*win]; sp=[CubicSpline(ks,s,axis=0) for s in S]
    dk=2*np.pi/m.t0/kf_per; kf=np.r_[np.geomspace(4e-6,40*dk,160)[:-1],np.arange(40*dk,ks[-1],dk)]; wk=np.gradient(kf); jt,dxj=bessel(ks[-1]*14600)
    _g.update(src=sp,t=t,chi=np.ascontiguousarray(chi),wt=np.ascontiguousarray(wt),li=LL.astype(np.int32),jt=jt,dxj=dxj)
    with mp.get_context('fork').Pool(np_) as p: R=p.map(_los,np.array_split(kf,np_*8))
    T,E,Ph=[np.concatenate([r[i] for r in R]) for i in range(3)]; pr=A_S*(kf/.05)**(N_S-1)/kf*wk*4*np.pi
    d=dict(l=LL,tt=pr@T**2,ee=pr@E**2,te=pr@(T*E),pp=pr@Ph**2,zre=m.zre,t0=m.t0)
    # lensing at l>=60: Limber, C=int dchi/chi^2 W^2 P_{phi+psi}(k=(l+1/2)/chi); needs k beyond the C_l grid
    i0=np.searchsorted(t,1500.); kx=np.r_[ks[::4][:-1],np.geomspace(.36,3.,14)]; tt=t[i0::6]
    _g.update(x=x[i0::6],kw=dict(rtol=1e-6,atol=1e-8))
    with mp.get_context('fork').Pool(np_) as p: W=np.array(p.map(_one,kx[::-1],chunksize=1))[::-1]
    we=W[:,:,0]+W[:,:,1]; ch=m.t0-tt; w1=np.maximum(chs-ch,0)/(chs*ch); lim=[]
    for l in LL:
        kk=(l+.5)/ch; ok=(kk<kx[-1])&(ch<chs); T_=np.array([np.interp(np.log(kk[j]),np.log(kx),we[:,j]*kx**1.5) for j in np.where(ok)[0]]); y=w1[ok]**2/ch[ok]**2*2*np.pi**2/kk[ok]**6*A_S*(kk[ok]/.05)**(N_S-1)*T_**2
        lim.append(abs(np.trapezoid(y,ch[ok])) if ok.sum()>3 else 0)
    d['pp_limber']=np.array(lim)
    if full: d.update(O=O,ks=ks,x=x)
    return d
KT=REF['KT']; ZT=np.array([1e6,1e5,3e4,1e4,3400,2000,1500,1100,800,500,264,100,50,30,20,10,8,6,5,4,3,2,1.5,1,.7,.5,.3,.1,0.])
KP=np.geomspace(1e-4,1.,121)
