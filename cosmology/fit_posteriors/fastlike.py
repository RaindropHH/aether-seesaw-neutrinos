"""Polynomial emulator of the CLASS output (fitted to the design runs) + vectorised copies of the stock likelihoods + vectorised Metropolis sampler.
Everything Gaussian in the theory vector is a quadratic form in the emulator weights; low-l TT/EE are evaluated ell by ell. check.py compares with the stock likelihoods."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,os,glob,json,time
R=CROOT; HERE=R+'/fit_posteriors'
for p in (R+'/setup',R+'/validation',HERE):
    if p not in sys.path: sys.path.insert(0,p)
import numpy as np
from itertools import combinations_with_replacement as cwr
from fitlib import *
import fitlib
from design import X0,SL,SC,C2MAX,MMAX,names,classpar
LIKS.update({'sixdf':('bao.sixdf_2011_bao',{},[]),'mgs':('bao.sdss_dr7_mgs',{},[]),'dr12':('bao.sdss_dr12_consensus_bao',{},[]),'pantheon':('sn.pantheon',{},[]),'jla':('sn.jla_lite',{},[])})
CL=('tt','te','ee','bb','pp')

class Basis:
    """polynomials in u=(x-X0-SL c2)/SC, v (c2), s (m_nu): full quadratic + the cubic terms with v or s + pure cubes"""
    def __init__(s,m):
        s.m=m; s.d=len(names(m)); n=s.d; s.T=[()]+[(i,) for i in range(n)]+list(cwr(range(n),2))
        s.T+=[t for t in cwr(range(n),3) if any(i>=6 for i in t) or t[0]==t[2] or 0 in t]
        if n==8: s.T+=[(6,)*4,(7,)*4,(6,6,7,7),(7,7,7,6),(6,6,6,7)]
        else: s.T+=[(6,)*4]
        s.K=len(s.T); s.P=np.zeros((s.K,n),int)
        for k,t in enumerate(s.T):
            for i in t: s.P[k,i]+=1
    def z(s,X):
        X=np.atleast_2d(X); Z=np.empty_like(X); Z[:,:6]=(X[:,:6]-X0-SL*X[:,6:7])/SC/2; Z[:,6]=X[:,6]/(C2MAX/2)-1
        if s.d==8: Z[:,7]=X[:,7]/(MMAX/2)-1
        return Z
    def __call__(s,X):
        Z=s.z(X); o=np.ones((len(Z),s.K)); pw=[np.ones_like(Z),Z,Z**2,Z**3,Z**4]
        for i in range(s.d):
            for e in range(1,5):
                k=np.where(s.P[:,i]==e)[0]
                if len(k): o[:,k]*=pw[e][:,i:i+1]
        return o

class Emu:
    def __init__(s,m,nmax=None,hold=0):
        f=sorted(glob.glob(HERE+'/design/%s/????.npz'%m))[:nmax]; s.m=m; s.B=Basis(m); D=[np.load(a) for a in f]; X=np.array([d['x'] for d in D]); s.X=X; n=len(X)-hold; s.n=n
        Ph=s.B(X[:n]); s.pinv=np.linalg.pinv(Ph,rcond=1e-10); s.files=f; s.cond=np.linalg.cond(Ph)
        s.C={}
        for k in CL+('DA','H','DAb','Hb','der'): Y=np.array([d[k] for d in D]); s.C[k]=s.pinv@Y[:n]
        s.basis_dicts=[{k:s.C[k][j] for k in CL} for j in range(s.B.K)]
    def __call__(s,x):
        w=s.B(x)[0]; return {k:w@v for k,v in s.C.items()}

def binmat(ob,which):  # rows: bins of a pliklite-type likelihood for one spectrum; returns (index, matrix on l)
    cols=[];
    for tp in range(3): cols.append(ob.used_bins[tp])
    return cols

class Fast:
    """keys: likelihood keys; emu: Emu. chi2(X (n,d), Q dict of arrays) -> (n,) total -2lnL incl. Gaussian nuisance priors."""
    def __init__(s,keys,emu,extra=None,dCl=None):
        s.L=Likes(keys); s.keys=keys; s.e=emu; s.nuis=s.L.nuis; s.extra=extra or []; E=emu; K=E.B.K
        ts=E.basis_dicts
        if 'camspec' in keys: s.L.fc.set_theories(ts); fc=s.L.fc; s.Gtt=fc.Gtt.reshape(K,5,K,5).transpose(1,3,0,2).copy(); s.Gtf=fc.Gtf.reshape(K,5,-1)
        if 'actlens' in keys:
            s.L.fl.set_theories(ts); s._gauss('actlens',s.L.fl.d-s.L.fl.p0,s.L.fl.V.T,s.L.fl.C)
        for k in ('pliklite','planckcut'):
            if k in keys: 
                ob=s.L.o[k]; V=np.zeros((3,len(ob.used_indices),K)); ix=0
                for tp,c in enumerate(('tt','te','ee')):
                    for i in ob.used_bins[tp]: V[tp,ix]=E.C[c][:,ob.blmin[i]:ob.blmax[i]+1]@ob.weights[ob.blmin[i]:ob.blmax[i]+1]; ix+=1
                s._block(k,ob.X_data,V.sum(0)[None],ob.invcov)
        if 'actlite' in keys:
            ob=s.L.o['actlite']; V=np.zeros((3,len(ob.data_vec),K)); b={'tt':0,'te':1,'et':1,'ee':2}
            for m in ob.spec_meta: V[b[m['pol']],m['idx']]=m['window'].weight.T@E.C[m['pol'] if m['pol']!='et' else 'te'][:,m['window'].values].T
            s._block('actlite',ob.data_vec,V,ob.inv_cov)
        if 'pr3lens' in keys:   # affine in (pp ; CMB/A^2)
            ob=s.L.o['pr3lens']
            def pred(d):
                ob.get_theory_map_cls(d,{'A_planck':1.}); return ob.get_binned_map_cls(ob.map_cls)[:,0].copy()
            n=ob.pcl_lmax+1; z={k:np.zeros(n) for k in CL}; p0=pred(z); g=lambda j,ks:{k:(E.C[k][j,:n] if k in ks else z[k]) for k in CL}
            Vp=np.array([pred(g(j,('pp',)))-p0 for j in range(K)]).T; Vc=np.array([pred(g(j,('tt','te','ee','bb')))-p0 for j in range(K)]).T
            s._block('pr3lens',np.array([b[0,0] for b in ob.bandpower_matrix])-p0,np.array([Vp,Vc]),ob.covinv)
        s.bao=[]
        for k in keys:
            if LIKS[k][0].startswith('bao.'):
                ob=s.L.o[k]; F0=[]
                for f in E.files[:E.n]:
                    s.L.prov.t=np.load(f)
                    if getattr(ob,'use_grid_1d',False): F0.append(np.atleast_1d(ob.theory_fun(ob.redshift,ob.observable_1)))
                    else: F0.append(np.array([ob.theory_fun(z,o) for z,o in zip(ob.data['z'],ob.data['observable'])]).T[0])
                C=E.pinv@np.array(F0); s.bao.append((k,ob,C))
        s.sn={}
        for k in keys:
            if LIKS[k][0].startswith('sn.'):
                a=[];
                for f in E.files[:E.n]: s.L.prov.t=np.load(f); a.append((float(s.L.prov.t['der'][1]),-2*float(np.squeeze(s.L.o[k].logp()))))
                a=np.array(a); p=np.polyfit(a[:,0]-.3,a[:,1],4); r=a[:,1]-np.polyval(p,a[:,0]-.3); s.sn[k]=p; print(k,'chi2(Omega_m) fit rms',r.std())
        if 'lowTT' in keys:
            o=s.L.o['lowTT']; s.tt=(o._prior_bounds,o._spline,o._spline_derivative,o._mu,o._covinv,o._offset)
        s.dCl=dCl
    def _gauss(s,k,d,V,C): s.__dict__.setdefault('g',{})[k]=(d@C@d,V.T@(C@d),V.T@C@V)
    def _block(s,k,d,V,C):   # residual = d - sum_b c_b V_b w
        n=len(V); CV=[C@v for v in V]; s.__dict__.setdefault('b',{})[k]=(d@C@d,np.array([c.T@d for c in CV]),np.array([[V[i].T@CV[j] for j in range(n)] for i in range(n)]))
    def parts(s,X,Q):
        """Q: dict nuisance -> (n,)"""
        n=len(X); W=s.e.B(X); o={}; Q=dict(Q)
        if s.L.act_ties: Q['A_planck']=Q['A_act']
        A2=Q['A_planck']**2 if 'A_planck' in Q else np.ones(n)
        if 'camspec' in s.keys:
            fc=s.L.fc; N=fc.ncl; co=np.zeros((n,1+3*N)); co[:,0]=1
            for j,(a,p) in enumerate((('amp_143','n_143'),('amp_217','n_217'),('amp_143x217','n_143x217'))):
                q=fc.w/(Q[p][:,None]-fc.nodes+1e-14); co[:,1+j*N:1+(j+1)*N]=-(Q[a]/A2)[:,None]*q/q.sum(1)[:,None]
            cT=-np.stack([np.ones(n)]*3+[1/Q['calTE'],1/Q['calEE']],1)/A2[:,None]
            c=np.einsum('ni,ij,nj->n',co,fc.Gff,co,optimize=True); 
            tf=np.stack([((W@s.Gtf[:,b])*co).sum(1) for b in range(5)],1); c=c+2*(tf*cT).sum(1)
            for a in range(5):
                for b in range(a+1): c=c+(1 if a==b else 2)*cT[:,a]*cT[:,b]*((W@s.Gtt[a,b])*W).sum(1)
            o['camspec']=c
        for k,(c0,l,G) in getattr(s,'g',{}).items(): o[k]=c0-2*W@l+((W@G)*W).sum(1)
        for k,(c0,l,G) in getattr(s,'b',{}).items():
            if k=='actlite': cb=np.stack([1/Q['A_act']**2,1/Q['A_act']**2/Q['P_act'],1/Q['A_act']**2/Q['P_act']**2],1)
            elif k=='pr3lens': cb=np.stack([np.ones(n),1/A2],1)
            else: cb=(1/A2)[:,None]
            c=np.full(n,c0)
            for i in range(len(l)):
                c=c-2*cb[:,i]*(W@l[i])
                for j in range(i+1): c=c+(1 if i==j else 2)*cb[:,i]*cb[:,j]*((W@G[i,j])*W).sum(1)
            o[k]=c
        if 'lowTT' in s.keys:
            pb,sp,ds,mu,ci,off=s.tt; t=W@s.e.C['tt'][:,2:30]/A2[:,None]; bad=((t<pb[:,0])|(t>pb[:,1])).any(1); t=np.clip(t,pb[:,0],pb[:,1]); x=np.empty_like(t); lj=0
            for i in range(28): x[:,i]=sp[i](t[:,i]); g=ds[i](t[:,i]); bad|=g<=0; lj=lj+np.log(np.maximum(g,1e-300))
            r=x-mu; o['lowTT']=np.where(bad,np.inf,-2*(lj-.5*((r@ci)*r).sum(1)-off))
        for k in ('lowEE','lowEEsroll2'):
            if k in s.keys:
                T=s.L.tab[k]; x=(W@s.e.C['ee'][:,2:30])/(A2[:,None]*1e-4)-.5; i=np.clip(np.floor(x).astype(int),0,T.shape[0]-2); f=x-i; j=np.arange(28); o[k]=-2*((1-f)*T[i,j]+f*T[i+1,j]).sum(1)
        for k,ob,C in s.bao:
            p=W@C
            if getattr(ob,'use_grid_1d',False): y=p[:,0]; lo,hi=ob.grid_data[0,0],ob.grid_data[-1,0]; o[k]=np.where((y>lo)&(y<hi),-2*ob.interpolator(np.clip(y,lo,hi)),np.inf)
            elif not hasattr(ob,'invcov'): o[k]=-2*np.array([float(np.squeeze(ob.logpdf(np.atleast_1d(v)))) for v in p[:,0]])
            else: r=p-ob.data['value'].values; o[k]=((r@ob.invcov)*r).sum(1)
        if s.sn or s.extra:
            D=W@s.e.C['der']
            for k,p in s.sn.items(): o[k]=np.polyval(p,D[:,1]-.3)
            for nm,f in s.extra: o[nm]=f(D)
        return o
    def prior(s,Q): return sum((((Q[n]-m)/e)**2 for n,(m,e) in GPRIOR.items() if n in s.nuis),0.)
    def der(s,X): return s.e.B(X)@s.e.C['der']

_cc=None
def crit(ob,oc):
    """c2_crit for B, quadratic fit to aefit.c2crit (checked in check.py)"""
    global _cc
    f=lambda a,b:np.stack([np.ones_like(a),a,b,a*a,a*b,b*b,a**3,a*a*b,a*b*b,b**3],-1)
    if _cc is None:
        from aefit import c2crit
        g=np.array([(a,b) for a in np.linspace(.0215,.0235,7) for b in np.linspace(.110,.127,9)]); y=np.array([c2crit(a,b,.1) for a,b in g]); A=f((g[:,0]-.0224)/.001,(g[:,1]-.118)/.008); _cc=np.linalg.lstsq(A,y,rcond=None)[0]; assert abs(A@_cc-y).max()<2e-8
    return f((ob-.0224)/.001,(oc-.118)/.008)@_cc

class Post:
    """posterior for a model. mode of c2: 'free' [0,C2MAX] flat; a number: fixed; B: c2 in [crit,C2MAX] flat. mnu flat [0,MMAX] or fixed."""
    def __init__(s,fast,c2='free',mnu='free',taumin=.01):
        s.f=fast; s.m=fast.e.m; s.nu=fast.nuis; s.c2=c2; s.mnu=mnu; s.taumin=taumin
        s.free=list(range(6))+([6] if c2=='free' else [])+([7] if s.m=='mnu' and mnu=='free' else [])
        s.nc=len(s.free); s.d=s.nc+len(s.nu); s.x0=np.r_[X0,2.5e-3,.05][:len(names(s.m))]; s.sx=np.r_[SC,1e-3,.05][:len(names(s.m))]
        if c2=='crit': s.x0[6]=2.6e-3
        elif c2!='free': s.x0[6]=c2
        if s.m=='mnu' and mnu!='free': s.x0[7]=mnu
        s.q0=np.array([NUIS[k][0] for k in s.nu]); s.sq=np.array([NUIS[k][1] for k in s.nu]); s.lo=np.array([NUIS[k][2] for k in s.nu]); s.hi=np.array([NUIS[k][3] for k in s.nu])
    def split(s,Y):
        X=np.tile(s.x0,(len(Y),1)); X[:,s.free]+=Y[:,:s.nc]*s.sx[s.free]; q=s.q0+s.sq*Y[:,s.nc:]
        if s.c2=='crit': X[:,6]=crit(X[:,1],X[:,2])*1.0001
        return X,{k:q[:,i] for i,k in enumerate(s.nu)},q
    def m2l(s,Y,parts=False):
        X,Q,q=s.split(Y); bad=(q<s.lo).any(1)|(q>s.hi).any(1)|(X[:,5]<s.taumin)|(X[:,6]<0)|(X[:,6]>C2MAX)|(abs(s.f.e.B.z(X)[:,:6])>2.6).any(1)
        if s.m=='B': bad|=X[:,6]<crit(X[:,1],X[:,2])
        if s.m=='mnu': bad|=(X[:,7]<0)|(X[:,7]>MMAX)
        o=s.f.parts(X,Q); v=sum(o.values())+s.f.prior(Q); v=np.where(bad|~np.isfinite(v),np.inf,v)
        return (v,o,X,Q) if parts else v

def sample(P,nstep=6000,nch=256,seed=0,burn=.33,thin=10,verbose=True):
    """many independent Metropolis chains, proposal covariance adapted during burn-in only. returns dict"""
    rng=np.random.default_rng(seed); d=P.d; Y=rng.normal(size=(nch*4,d))*.5
    v=P.m2l(Y); i=np.argsort(v)[:nch]; Y,v=Y[i],v[i]
    # start-up: differential evolution moves until the ensemble settles, then plain Metropolis with the ensemble covariance
    for t in range(1500):
        a,b=rng.integers(nch,size=(2,nch)); g=(2.38/np.sqrt(2*d) if t%10 else 1.); Z=Y+g*(Y[a]-Y[b])+1e-3*rng.normal(size=Y.shape); vz=P.m2l(Z); ok=np.log(rng.random(nch))<(v-vz)/2; Y=np.where(ok[:,None],Z,Y); v=np.where(ok,vz,v)
    nb=int(nstep*burn); A=np.linalg.cholesky(np.cov(Y.T)+1e-8*np.eye(d)); out=[];ov=[];ac=0; hist=[]; f=2.38/np.sqrt(d)
    for t in range(nstep):
        Z=Y+f*rng.normal(size=Y.shape)@A.T; vz=P.m2l(Z); ok=np.log(rng.random(nch))<(v-vz)/2; Y=np.where(ok[:,None],Z,Y); v=np.where(ok,vz,v)
        if t<nb:
            hist.append(Y.copy())
            if t in (nb//4,nb//2,3*nb//4): A=np.linalg.cholesky(np.cov(np.concatenate(hist[-nb//5:]).T)+1e-9*np.eye(d))
        else:
            ac+=ok.mean()
            if (t-nb)%thin==0: out.append(Y.copy()); ov.append(v.copy())
    S=np.array(out); V=np.array(ov); n=len(S); mu=S.mean(0); W=S.var(0,ddof=1).mean(0); Bv=mu.var(0,ddof=1); Rh=np.sqrt((W*(n-1)/n+Bv)/W)-1; W2=S[n//2:].mean((0,1))-S[:n//2].mean((0,1)); neff=W/Bv*nch
    r=dict(Y=S.reshape(-1,d),v=V.ravel(),Rm1=Rh.max(),neff=neff.min(),drift=(abs(W2)/S.std((0,1))).max(),acc=ac/(nstep-nb))
    if verbose: print('   accept %.2f  max R-1 %.4f  min N_eff(total) %.0f  half drift %.3f sigma  best %.2f'%(r['acc'],r['Rm1'],r['neff'],r['drift'],v.min()),flush=True)
    return r
def evidence(P,r,n=60000,seed=1,df=5):
    """ln of int exp(-chi2/2) dY by importance sampling from a multivariate t fitted to the chain; (Y units: sx, sq)"""
    rng=np.random.default_rng(seed); mu=r['Y'].mean(0); C=np.cov(r['Y'].T); A=np.linalg.cholesky(C)*1.05; d=P.d
    z=rng.normal(size=(n,d)); g=rng.chisquare(df,n)/df; Y=mu+(z/np.sqrt(g)[:,None])@A.T
    from scipy.special import gammaln
    q=(((Y-mu)@np.linalg.inv(A).T)**2).sum(1); lq=gammaln((df+d)/2)-gammaln(df/2)-d/2*np.log(df*np.pi)-np.log(np.diag(A)).sum()-(df+d)/2*np.log1p(q/df)
    v=np.concatenate([P.m2l(Y[i:i+2000]) for i in range(0,n,2000)]); lw=-v/2-lq; m=lw.max(); w=np.exp(lw-m); return m+np.log(w.mean()),w.std()/w.mean()/np.sqrt(n)
