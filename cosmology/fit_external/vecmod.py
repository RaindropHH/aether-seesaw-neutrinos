"""Transverse (vector) modes: relics + aether V + metric shift B, c13=0. Units Mpc. Equations (derived/checked in a1_vector_symbolic.py):
 V:   c14 (aV)''/a + [c1 k^2 + 3c2(H^2-H') - K W0] V = (K/a^4) <q w I>,  K=3a^2 rho_c-units
 B:   k^2 B = (2K/a^4) <q I>            (canonical momentum density of the relics; CDM and baryon-photon canonical vorticity set to 0)
 rel: Psi = sqrt(1-mu^2) cos(phi) g ,  g' + i k mu v g = i k mu D (B - w V),   I = (1/4) int(1-mu^2) g dmu
Exact oscillator stepping with sources linear in time; V,B solved implicitly. c14=0: V algebraic."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; F=CROOT; sys.path[:0]=[F+'/derive_action',F+'/validation']
from aboltz import *
BF=dict(h=.68791,wb=.0222602,wc=.1181326)   # CMB+DESI best fit of B, x=1e-4
def cosmo(b,c2,nq=16,c=BF): m=portal(.1 if b=='B' else 0.); return Cosmo(mp=[m.mean()] if b=='B' else m,c2=c2,nq=nq,**c)
def coef(c,a):
    ep,v,w=c.disp(a); H,dH=c.calH(a); K=3*a*a*H100**2; W0=c.rel(a)[2]; Winf=W0-np.sum(c.w*c.D*c.q*w*w/v)/3/a**4
    return ep,v,w,H,-3*dH,K,W0,Winf                 # -3dH = 3(H^2-H')
def c2hom(c,n=1500):
    r=[]; A=np.exp(-np.linspace(0,np.log(2e4),n))
    for a in A: _,_,_,H,X,K,W0,Wi=coef(c,a); r.append((K*W0/X,K*Wi/X))
    return A,np.array(r)
def run(c,k,c1,c14=0.,a0=1/3000.,nmu=None,metric=True,seed='boost',eta=.25,out=False,kill=1e12):
    x0=np.log(a0); xs=[x0]; 
    # time grid
    T=[c.tau(a0)]; te=c.tau(1.); xg=c.xg; tg=c.taug
    while T[-1]<te:
        a=np.exp(np.interp(T[-1],tg,xg)); H=c.calH(a)[0]; hh=min(.04/H,eta/k)
        if c14>0: hh=min(hh,.25/np.sqrt((c1*k*k+3*c.c2*H*H*1.5)/c14))
        T.append(T[-1]+hh)
    T[-1]=te; T=np.array(T); A=np.exp(np.interp(T,tg,xg)); nmu=nmu or int(60+1.3*k*te/2)
    m,wm=np.polynomial.legendre.leggauss(nmu); m=.5*(m+1); wm=.5*wm*(1-m*m)/2          # I = (1/2) int_0^1 (1-mu^2) Re g dmu
    D=c.D; nq=len(D); rng=np.random.default_rng(1 if seed=='boost' else seed)
    z=(np.outer(-D,np.ones(nmu)) if seed=='boost' else np.outer(-D,1)*rng.normal(size=(nq,1))*np.polynomial.polynomial.polyval(m*m,rng.normal(size=4))[None])+0j
    casW=(c.w/(-D))[:,None]*wm[None]; N0=np.sqrt((casW*abs(z)**2).sum())
    def solve(cf,Iz,Lv,Lb,wv,a):   # I_q = Iz + Lb*B + Lv*V ; returns V,B with c14=0
        ep,v,w,H,X,K,W0,Wi=cf; P=K/a**4*c.w*c.q
        a11=c1*k*k+c.c2*X-K*W0-np.sum(P*w*Lv); a12=-np.sum(P*w*Lb); b1=np.sum(P*w*Iz)
        a21=-2*np.sum(P*Lv); a22=k*k-2*np.sum(P*Lb); b2=2*np.sum(P*Iz)
        if not metric: return b1/a11,0.
        d=a11*a22-a12*a21; return (b1*a22-a12*b2)/d,(a11*b2-a21*b1)/d
    cf=coef(c,A[0]); I=(z.real*wm).sum(1); O=np.zeros(nq); V,B=solve(cf,I,O,O,0,A[0]); 
    y=A[0]*V; yd=0.; R=[]
    if c14>0:
        gacc=lambda cf,V,I,a:(np.sum(cf[5]/a**4*c.w*c.q*cf[2]*I)-(c1*k*k+c.c2*cf[4]-cf[5]*cf[6])*V)*a/c14
        ac=0.
    R.append((A[0],1.,V,B))
    for n in range(len(T)-1):
        h=T[n+1]-T[n]; a1=A[n+1]; am=np.exp(np.interp(T[n]+h/2,tg,xg)); vm=c.disp(am)[1]; w0=cf[2]; cf1=coef(c,a1); w1=cf1[2]
        th=k*h*np.outer(vm,m); E=np.exp(-1j*th); sm=th<1e-3; ts=np.where(sm,1.,th)
        i0=np.where(sm,1-1j*th/2-th**2/6,(1-E)/(1j*ts)); i1=np.where(sm,.5-1j*th/6-th**2/24,(1-i0)/(1j*ts))   # int e^{-i th(1-s)} ds ; same with s
        km=1j*k*h*m[None]*D[:,None]; z=E*z+km*(i0-i1)*(B-w0*V)[:,None]; G=km*i1                                  # + G*(B1-w1 V1)
        Iz=(z.real*wm).sum(1); Lb=(G.real*wm).sum(1); Lv=-w1*Lb
        if c14==0: V1,B1=solve(cf1,Iz,Lv,Lb,0,a1)
        else:      # Newmark average acceleration for y=aV, with implicit response of the relics
            P=cf1[5]/a1**4*c.w*c.q; yp=y+h*yd+h*h/4*ac; f1=a1/c14
            # ac1 = f1*[ sum P w (Iz+Lb B+Lv V) - Dv V ],  V=(yp+h^2/4 ac1)/a1 ; B eq.
            Dv=c1*k*k+c.c2*cf1[4]-cf1[5]*cf1[6]; w=w1; al=np.sum(P*w*Lv)-Dv; be=np.sum(P*w*Lb) if metric else 0; b1=np.sum(P*w*Iz)
            a22=k*k-2*np.sum(P*Lb); b2=2*np.sum(P*Iz); a21=2*np.sum(P*Lv)
            if metric: al2=al+be*a21/a22; c0=b1+be*b2/a22
            else: al2,c0=al,b1
            ac1=f1*(c0+al2*yp/a1)/(1-f1*al2*h*h/4/a1); y=yp+h*h/4*ac1; yd=yd+h/2*(ac+ac1); ac=ac1; V1=y/a1; B1=(b2+a21*V1)/a22 if metric else 0.
        z=z+G*(B1-w1*V1)[:,None]; V,B,cf=V1,B1,cf1; NN=np.sqrt((casW*abs(z)**2).sum())/N0; R.append((a1,NN,V,B))
        if not np.isfinite(NN) or NN>kill: break
    R=np.array(R); return R if out else (R[:,1].max(),R[-1,1],abs(R[:,2]).max())
