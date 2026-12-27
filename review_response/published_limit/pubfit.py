"""emulator of the public 2019 EFTCAMB (design runs of emdesign.py) + likelihoods + posterior on (100thMC, ob, oc, lnA, ns, tau, log10 c2, log10 eta [, mnu]; A_planck).
Likelihood code: fastlike.Fast of cosmology/fit_posteriors (vectorised copies of the stock likelihoods)."""
import sys,os,glob,json,time
R=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology'; HERE=os.path.dirname(os.path.abspath(__file__))
for p in (R+'/setup',R+'/validation',R+'/fit_posteriors',HERE):
    if p not in sys.path: sys.path.insert(0,p)
import numpy as np
import fastlike as FL
from fastlike import *
from emdesign import X0,SL,SC,AMAX,MMAX,LRMIN,LRMAX
from itertools import combinations_with_replacement as cwr
HERE=os.path.dirname(os.path.abspath(__file__))
NODE=np.array([-7.,-5.,-4.,-3.,-2.,-1.,-.4,.3,1.,1.7]); CL=('tt','te','ee','bb','pp')
class PB:
    """basis: GR part poly(theta) (quadratic + pure cubes) ; response A*hat_n(log rho)*(1,theta_i) , A^2 hat_n, A^3 (rho high/low) ; mnu: s, s^2, s^3, s theta_i, s A hat_n"""
    def __init__(s,m):
        s.m=m; s.nn=len(NODE); s.quad=list(cwr(range(6),2)); s.cub=list(cwr(range(6),3)); s.K=1+6+len(s.quad)+len(s.cub)+s.nn*(1+6+1)+2+len(FN)-2+((3+6+s.nn+1) if m=='mnu' else 0)
    def __call__(s,X):
        X=np.atleast_2d(X); A=X[:,6:7]/AMAX; T=(X[:,:6]-X0-SL*X[:,6:7])/SC/2; lr=np.clip(X[:,7],NODE[0],NODE[-1]); n=len(X)
        H=np.zeros((n,s.nn)); i=np.clip(np.searchsorted(NODE,lr)-1,0,s.nn-2); f=(lr-NODE[i])/(NODE[i+1]-NODE[i]); H[np.arange(n),i]=1-f; H[np.arange(n),i+1]=f
        o=[np.ones((n,1)),T]+[(T[:,a]*T[:,b])[:,None] for a,b in s.quad]+[(T[:,a]*T[:,b]*T[:,c])[:,None] for a,b,c in s.cub]+[A*H]+[A*H*T[:,k:k+1] for k in range(6)]+[A**2*H,A**3*f_hi(lr),A**3*(1-f_hi(lr)),A*fine(lr)]
        if s.m=='mnu': S=X[:,8:9]/MMAX; o+=[S,S**2,S**3]+[S*T]+[S*A*H,S**2*A]
        return np.hstack(o)
FN=np.array([-1.1,-.95,-.82,-.72,-.65,-.58,-.5,-.4,-.25,0.])   # fine nodes: narrow resonance of the khronon (speed^2=c2/eta=0.1-0.6) with the photon-baryon sound waves, seen with early switch-on (t_out.py)
def fine(lr):
    j=np.arange(1,len(FN)-1); l=lr[:,None]; return np.clip(np.minimum((l-FN[j-1])/(FN[j]-FN[j-1]),(FN[j+1]-l)/(FN[j+1]-FN[j])),0,1)
def f_hi(lr): return (np.clip(lr+2,0,2)/2)[:,None]
class PEmu:
    """global weighted least squares over all design sets: the GR part and the neutrino-mass part are common to all variants (early, late, ...), the response to (A, rho) is separate for each.
    hold: every hold-th file with number >=1000 (focused design) is left out for testing"""
    def __init__(s,m,w,hold=0,sets=None):
        B0,B1=PB('massless'),PB('mnu'); nG=1+6+len(B0.quad)+len(B0.cub); nR=B0.K-nG; s.m=m; s.B=B1 if m=='mnu' else B0; nS=B1.K-B0.K   # nS: S,S2,S3,S*T (9), S A H (nn), S2 A
        sets=sets or sorted(os.path.basename(d) for d in glob.glob(HERE+'/design/*_*') if len(glob.glob(d+'/????.npz'))>=120); var=sorted(set(q.split('_')[1] for q in sets)); hasm=any(q.startswith('mnu') for q in sets); nv=len(var); ncol=nG+nv*nR+(1+9+nv*(nS-9) if hasm else 0)
        A=[];X=[];F=[];H=[];wt=[]; tags=[]
        for q in sets:
            mm,ww=q.split('_'); k=var.index(ww); f=sorted(glob.glob(HERE+'/design/%s/????.npz'%q)); D=[np.load(a) for a in f]; x=np.array([d['x'] for d in D]); Ph=(B1 if mm=='mnu' else B0)(x); a=np.zeros((len(x),ncol)); a[:,:nG]=Ph[:,:nG]; a[:,nG+k*nR:nG+(k+1)*nR]=Ph[:,nG:nG+nR]
            if mm=='mnu': o=nG+nv*nR; a[:,o]=1; a[:,o+1:o+10]=Ph[:,nG+nR:nG+nR+9]; a[:,o+10+k*(nS-9):o+10+(k+1)*(nS-9)]=Ph[:,nG+nR+9:]
            T=(x[:,:6]-X0-SL*x[:,6:7])/SC; wt.append(1/(1+(T**2).sum(1)/10+(x[:,6]/.012)**2)); A.append(a); X+=list(x); F+=D; num=np.array([int(os.path.basename(g)[:4]) for g in f]); H.append((num>=1000)&(num%hold==0) if hold else np.zeros(len(x),bool)); tags+=[q]*len(x)
        A=np.vstack(A); H=np.concatenate(H); wt=np.concatenate(wt); T=~H; s.n=int(T.sum()); s.ncol=ncol
        # robust fit: runs with large c2/eta and large A carry spurious TT power at l>1500 (accuracy artefact of the code, t_art.py); they are down-weighted by their own residual
        lr_=[220,600,1000,1400,1700,2000,2300,2450]; tt=np.array([d['tt'][lr_] for d in F]); u=1/tt; wr=np.ones(len(A)); FT=[d for d,t in zip(F,T) if t]
        for it in range(12):
            W=wt*wr; q=np.sqrt(W[T]); G=np.linalg.lstsq(A[T]*q[:,None],tt[T]*q[:,None],rcond=1e-10)[0]; e_=np.sqrt((((A@G)*u-1)**2).mean(1)); s0=1.5*np.median(e_[T&(wt>np.quantile(wt,.5))]); wr=1/(1+(e_/s0)**2)
        s.res=e_; s.wr=wr; q=np.sqrt(wt*wr)[T]; P=np.linalg.pinv(A[T]*q[:,None],rcond=1e-10)*q; s.s0=s0; s.Xall=np.array([np.pad(x,(0,9-len(x))) for x in X]); s.tags=np.array(tags)
        pick=np.zeros((s.B.K,ncol)); k=var.index(w); r=np.arange; pick[r(nG),r(nG)]=1; pick[nG+r(nR),nG+k*nR+r(nR)]=1
        if m=='mnu': o=nG+nv*nR; pick[0,o]=1; pick[nG+nR+r(9),o+1+r(9)]=1; pick[nG+nR+9+r(nS-9),o+10+k*(nS-9)+r(nS-9)]=1
        s.C={k2:pick@(P@np.array([d[k2] for d,t in zip(F,T) if t])) for k2 in CL+('der',)}
        t=np.array(tags)=='%s_%s'%(m,w); s.held=[(X[i],F[i]) for i in np.where(H&t)[0]]; s.basis_dicts=[{k:s.C[k][j] for k in CL} for j in range(s.B.K)]

SNP=np.load(HERE+'/sn_poly.npz') if os.path.exists(HERE+'/sn_poly.npz') else {}
def bk_lnL(AB):
    p=np.load(HERE+'/bk15_AB.npz'); return np.interp(AB,p['AB'],p['lnL'])
BKW=None
DATASETS={'BKP':(['lowTT','lowEE','pliklite'],['bk']),'BKP+lens+DES+Pth':(['lowTT','lowEE','pliklite','pr3lens'],['bk','pantheon','des']),'BKP+lens+DES+JLA':(['lowTT','lowEE','pliklite','pr3lens'],['bk','jla','des']),
          'noBK':(['lowTT','lowEE','pliklite','pr3lens'],['pantheon','des']),'BKP+lens':(['lowTT','lowEE','pliklite','pr3lens'],['bk']),'BKP+lens+Pth':(['lowTT','lowEE','pliklite','pr3lens'],['bk','pantheon'])}
class PPost:
    """coordinates Y: 6 LCDM (units SC around X0 + S A), A_planck, log10 c2, log10 eta [, mnu/.05]. gr=True: c2=eta=0. cut: optional N, rejects c2/eta>10^N"""
    LO,HI=-13.,.1
    def __init__(s,emu,data,gr=False,cut=None,des='gauss',taumin=.01,eta0=False,solsys=False):
        s.e=emu; s.keys,s.ex=DATASETS[data]; s.f=Fast(s.keys,emu); s.gr=gr; s.cut=cut; s.des=des; s.mn=emu.m=='mnu'; s.S=SL.copy(); s.taumin=taumin; s.eta0=eta0
        s.d=7+(0 if gr else (1 if eta0 else 2))+(1 if s.mn else 0); s.im=s.d-1 if s.mn else None
        z=np.load(HERE+'/bk15_bb.npz')['bb']; l=np.arange(len(z)); w=((l>=40)&(l<=330))*z*1.; s.bw=w/(w*z).sum(); s.bbC=emu.C['bb'][:,:len(z)]@s.bw
    def x(s,Y):
        n=len(Y); X=np.zeros((n,9 if s.mn else 8)); X[:,7]=0
        if s.gr: c2=eta=np.zeros(n)
        else: c2=10.**Y[:,7]; eta=np.zeros(n)+1e-13 if s.eta0 else 10.**Y[:,8]; X[:,7]=np.clip(np.log10(c2/eta),-7,LRMAX)
        A=1.5*c2+.5*eta; X[:,6]=A; X[:,:6]=X0+s.S*np.minimum(A,.05)[:,None]+SC*Y[:,:6]
        if s.mn: X[:,8]=Y[:,s.im]*.05
        return X,c2,eta
    def m2l(s,Y,parts=False):
        X,c2,eta=s.x(Y); Ap=1+.0025*Y[:,6]; bad=(X[:,6]>AMAX)|(X[:,5]<s.taumin)|(abs(Y[:,6])>10)|(abs((X[:,:6]-X0-SL*X[:,6:7])/SC)>5.3).any(1)
        if not s.gr:
            bad|=(Y[:,7]<s.LO)|(Y[:,7]>s.HI)
            if not s.eta0: bad|=(Y[:,8]<s.LO)|(Y[:,8]>s.HI)
            if s.cut is not None: bad|=(Y[:,7]-Y[:,8]>s.cut)
        if s.mn: bad|=(X[:,8]<0)|(X[:,8]>MMAX)
        Xs=X.copy(); Xs[:,6]=np.minimum(Xs[:,6],AMAX); o=s.f.parts(Xs,{'A_planck':Ap}); o['Aprior']=Y[:,6]**2; W=s.e.B(Xs); D=W@s.e.C['der'][:,:3]; F=(1-eta/2)/(1+1.5*c2); om=(X[:,1]+X[:,2]+(X[:,8]/94.07*(3.046/3)**.75 if s.mn else 0))/(D[:,0]/100)**2
        if 'bk' in s.ex: o['bk15']=-2*bk_lnL(W@s.bbC)
        for k in ('pantheon','jla'):
            if k in s.ex: o[k]=np.polyval(SNP[k],F*om-.3)
        if 'des' in s.ex:
            if s.des=='gauss': o['des']=((D[:,2]*np.sqrt(om/.3)-.783)/.023)**2+((om-.264)/.0255)**2
            else: o['des']=s.des(D[:,0],om,D[:,2],X,F)
        v=sum(o.values()); v=np.where(bad|~np.isfinite(v),np.inf,v)
        return (v,o,X,D,om,c2,eta,F) if parts else v
def run_chain(P,nstep=6000,nch=384,seed=0,thin=10,verbose=True):
    rng=np.random.default_rng(seed); d=P.d; Y=rng.normal(size=(nch*6,d))*.7; k0=7; nl=0 if P.gr else (1 if P.eta0 else 2)
    if nl: Y[:,7:7+nl]=rng.uniform(-13,-2.3,size=(len(Y),nl))
    if P.mn: Y[:,P.im]=rng.exponential(1.,len(Y))
    v=P.m2l(Y); i=np.argsort(v)[:nch*3]; i=rng.choice(i,nch,replace=False); Y,v=Y[i],v[i]; out=[];ov=[]; oth=[j for j in range(d) if j not in range(7,7+nl)]; ac=0; hist=[]
    for t in range(600):   # settle with DE moves in the non-log directions
        a,b=rng.integers(nch,size=(2,nch)); Z=Y.copy(); Z[:,oth]+=(.6 if t%10 else 1.)*(Y[a]-Y[b])[:,oth]+1e-3*rng.normal(size=(nch,len(oth)))
        if nl and t%3==0: Z[:,7:7+nl]=rng.uniform(-13,-1.8,size=(nch,nl))
        w=P.m2l(Z); ok=np.log(rng.random(nch))<(v-w)/2; Y=np.where(ok[:,None],Z,Y); v=np.where(ok,w,v)
    nb=nstep//3; Ch=np.linalg.cholesky(np.cov(Y[:,oth].T)+1e-6*np.eye(len(oth)))
    for t in range(nstep):
        Z=Y.copy(); m=t%3
        if nl==0 or m==0: Z[:,oth]+=2.2/np.sqrt(len(oth))*rng.normal(size=(nch,len(oth)))@Ch.T
        elif m==1:   # one or both log parameters redrawn from the prior or near the upper edge (symmetric independent mixture)
            j=rng.integers(3,size=nch); U=rng.uniform(-13,.1,size=(nch,nl)); loc=Y[:,7:7+nl]+.25*rng.normal(size=(nch,nl))
            for q in range(nl): Z[:,7+q]=np.where(j==0,U[:,q],np.where(j==1,loc[:,q],np.where(rng.random(nch)<.5,U[:,q],Y[:,7+q])))
        else: Z[:,oth]+=.8/np.sqrt(len(oth))*rng.normal(size=(nch,len(oth)))@Ch.T; Z[:,7:7+nl]+=.12*rng.normal(size=(nch,nl))
        w=P.m2l(Z); ok=np.log(rng.random(nch))<(v-w)/2; Y=np.where(ok[:,None],Z,Y); v=np.where(ok,w,v)
        if t<nb:
            hist.append(Y[:,oth].copy())
            if t in(nb//3,2*nb//3): Ch=np.linalg.cholesky(np.cov(np.concatenate(hist[-nb//4:]).T)+1e-8*np.eye(len(oth)))
        elif (t-nb)%thin==0: out.append(Y.copy()); ov.append(v.copy()); ac+=ok.mean()
    S=np.array(out); n=len(S); W=S.var(0,ddof=1).mean(0); B=S.mean(0).var(0,ddof=1); R1=np.sqrt((W*(n-1)/n+B)/W)-1
    return S,np.array(ov),dict(Rm1=float(R1.max()),neff=float((W/B*nch).min()))
def best(P,Y0,n=4000,seed=5):
    """minimum chi2 by shrinking random search from the best chain points"""
    rng=np.random.default_rng(seed); Y=Y0.copy(); v=P.m2l(Y); s=.3
    for t in range(n):
        a,b=rng.integers(len(Y),size=(2,len(Y))); Z=Y+rng.choice([.5,1.,.2])*(Y[a]-Y[b])+1e-4*rng.normal(size=Y.shape); w=P.m2l(Z); ok=w<v; Y=np.where(ok[:,None],Z,Y); v=np.where(ok,w,v)
        if v.max()-v.min()<1e-4: break
    i=np.argmin(v); return v[i],Y[i:i+1]
def q95(x,w=None): return float(np.quantile(x,.95))
def summary(P,S,V):
    Y=S.reshape(-1,P.d); v,o,X,D,om,c2,eta,F=P.m2l(Y,parts=True); ms=lambda a:[float(a.mean()),float(a.std())]
    r=dict(H0=ms(D[:,0]),Om=ms(om),s8=ms(D[:,2]),tau=ms(X[:,5]),lnA=ms(X[:,3]),ns=ms(X[:,4]),ob=ms(X[:,1]),oc=ms(X[:,2]),chi2mean=float(v.mean()))
    if P.mn: r['mnu95']=q95(X[:,8])
    if not P.gr:
        l=Y[:,7]; r.update(lc2_95=q95(l),lc2=ms(l),lc2_q=[float(q) for q in np.quantile(l,[.16,.5,.84,.975])]); r['G95']=q95(1-F)
        if not P.eta0: e=Y[:,8]; a2=eta*(eta*(1+2*c2)-c2)/(c2*(2-eta)); r.update(le95=q95(e),le=ms(e),al1=float(np.quantile(-4*eta,.05)),al2_95=q95(a2))
    j=np.argsort(v)[:60]; b,Yb=best(P,Y[j]); vb,ob,Xb,Db,omb,cb,eb,Fb=P.m2l(Yb,parts=True); r.update(chi2min=float(b),best=dict(H0=float(Db[0,0]),Om=float(omb[0]),s8=float(Db[0,2]),c2=float(cb[0]),eta=float(eb[0]),x=Xb[0].tolist()),parts={k:float(q[0]) for k,q in ob.items()}); r['DIC']=2*r['chi2mean']-r['chi2min']
    return r
