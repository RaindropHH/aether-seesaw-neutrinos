"""fitlib: fast best fits / profiles of CLASS models against the installed likelihoods.
 1. theory(params) -> dict of everything the likelihoods need (one CLASS run, in a subprocess pool).
 2. likelihood objects are the stock cobaya classes, called through a small fake provider.
 3. CamSpec: chi2 is an exact quadratic form in (T blocks, foreground shapes); compressed so nuisance profiling costs ms.
 4. minimise(): Taylor surrogate of the theory vector (central differences, all CLASS runs in parallel), minimised with the
    FULL likelihoods + nuisance, recentred until converged; the quoted chi2 is always from a real CLASS run at the final point.
Conventions: cl dict = D_l in muK^2 (T_FIRAS=2.7255) with l from 0; pp = [l(l+1)]^2 C_l^phiphi/2pi.
Any CLASS input can be a fit parameter; class_dir picks the CLASS copy (class_ref / class_aether)."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import os,sys,glob,time,json,copy
import numpy as np
F=CROOT; PK=F+'/packages'
TFIRAS=2.7255e6
NU={'m06':{'N_ur':2.0308,'N_ncdm':1,'m_ncdm':0.06},'massless':{'N_ur':3.044}}
BASE={'output':'tCl,pCl,lCl,mPk','lensing':'yes','non_linear':'hmcode','hmcode_version':'2015','P_k_max_1/Mpc':1.,'l_max_scalars':4000}
PREC={'default':{},'fit':{'l_logstep':1.025,'l_linstep':20,'l_max_g':40,'l_max_ur':35,'l_max_pol_g':60,'ur_fluid_approximation':2,'ur_fluid_trigger_tau_over_tau_k':130.,'radiation_streaming_approximation':2,'radiation_streaming_trigger_tau_over_tau_k':240.},
      'high':{'P_k_max_1/Mpc':10.,'accurate_lensing':1,'delta_l_max':1800,'l_logstep':1.025,'l_linstep':20,'perturbations_sampling_stepsize':0.05,'l_switch_limber':30.,'hyper_sampling_flat':32.,'l_max_g':40,'l_max_ur':35,'l_max_pol_g':60,'ur_fluid_approximation':2,'ur_fluid_trigger_tau_over_tau_k':130.,'radiation_streaming_approximation':2,'radiation_streaming_trigger_tau_over_tau_k':240.,'hyper_flat_approximation_nu':7000.,'transfer_neglect_delta_k_S_t0':0.17,'transfer_neglect_delta_k_S_t1':0.05,'transfer_neglect_delta_k_S_t2':0.17,'transfer_neglect_delta_k_S_e':0.17}}
ZBAO=np.array([0.295,0.51,0.706,0.934,1.321,1.484,2.33]); ZG=np.concatenate([np.linspace(0,.1,41),np.linspace(.11,2.6,250)])

def theory(par,class_dir=F+'/class_ref'):
    """par: full CLASS input dict. Returns dict of arrays, or None if CLASS fails."""
    p=glob.glob(class_dir+'/build/lib.*')[0]
    if p not in sys.path: sys.path.insert(0,p)
    import classy
    assert classy.__file__.startswith(class_dir),classy.__file__
    c=classy.Class(); lm=int(par['l_max_scalars'])
    try: c.set(par); c.compute()
    except classy.CosmoError as e: print('CLASS failed',str(e)[-300:],flush=True); return None
    x=c.lensed_cl(lm); l=np.arange(lm+1.); f=l*(l+1)/2/np.pi; d={k:x[k]*f*TFIRAS**2 for k in ('tt','te','ee','bb')}
    d['pp']=x['pp']*(l*(l+1))**2/2/np.pi
    d['DA']=np.array([c.angular_distance(z) if z>0 else 0. for z in ZG]); d['H']=np.array([c.Hubble(z) for z in ZG])
    d['DAb']=np.array([c.angular_distance(z) for z in ZBAO]); d['Hb']=np.array([c.Hubble(z) for z in ZBAO])
    d['der']=np.array([c.h()*100,c.Omega_m(),c.rs_drag(),c.sigma8(),c.theta_s_100(),c.get_current_derived_parameters(['z_reio'])['z_reio'],c.get_current_derived_parameters(['YHe'])['YHe']])
    c.struct_cleanup(); c.empty(); return d
DER=['H0','Omega_m','rdrag','sigma8','100theta_s','zreio','YHe']

class Provider:
    """minimal stand-in for cobaya's provider"""
    def __init__(s): s.t=None; s.p={}
    def get_Cl(s,ell_factor=False,units='FIRASmuK2'):
        n=len(s.t['tt']); l=np.arange(n); o={'ell':l}
        if ell_factor: o.update({k:s.t[k] for k in ('tt','te','ee','bb','pp')}); return o
        g=np.zeros(n); g[1:]=2*np.pi/(l[1:]*(l[1:]+1.)); 
        for k in ('tt','te','ee','bb'): o[k]=s.t[k]*g
        o['pp']=s.t['pp']*g*np.where(l>0,1/np.maximum(l*(l+1.),1),0); return o
    def _z(s,z,a,b):
        z=np.atleast_1d(z)
        if all(np.isclose(z,q,atol=1e-9).any() if 0 else np.min(abs(ZBAO-q))<1e-9 for q in z): return np.array([s.t[a][np.argmin(abs(ZBAO-q))] for q in z])
        from scipy.interpolate import CubicSpline
        return CubicSpline(ZG,s.t[b])(z)
    def get_angular_diameter_distance(s,z): return s._z(z,'DAb','DA')
    def get_Hubble(s,z,units='km/s/Mpc'): return s._z(z,'Hb','H')*(299792.458 if units=='km/s/Mpc' else 1.)
    def get_param(s,p):
        if p=='rdrag': return s.t['der'][2]
        return s.p[p]

class FastCamSpec:
    """exact compression of CamSpec NPIPE (power-law residual foreground model, cal0=cal2=1)"""
    def __init__(s,L,nch=22):
        s.L=L; s.ncl=nch; s.off=np.concatenate([[0],np.cumsum(L.used_sizes)]); N=len(L.data_vector)
        s.x=np.cos(np.pi*(np.arange(nch)+.5)/nch); s.nodes=2.5+2.5*s.x; w=(-1)**np.arange(nch)*np.sin(np.pi*(np.arange(nch)+.5)/nch); s.w=w
        fg=np.zeros((N,3*nch))
        for j,i in enumerate((1,2,3)):
            l=np.asarray(L.ell_ranges[i],float)[:,None]; fg[s.off[i]:s.off[i+1],j*nch:(j+1)*nch]=(l/1500)**s.nodes[None]
        s.fix=np.hstack([L.data_vector[:,None],fg]); s.Cfix=L.covinv@s.fix; s.Gff=s.fix.T@s.Cfix; s.N=N
    def blocks(s,t):
        L=s.L; V=np.zeros((s.N,5))
        for j,(i,k) in enumerate(((1,'tt'),(2,'tt'),(3,'tt'),(4,'te'),(5,'ee'))): V[s.off[i]:s.off[i+1],j]=t[k][np.asarray(L.ell_ranges[i])]
        return V
    def lag(s,n):
        d=n-s.nodes; k=np.argmin(abs(d))
        if abs(d[k])<1e-13: r=np.zeros(s.ncl); r[k]=1; return r
        q=s.w/d; return q/q.sum()
    def coef_fix(s,q):  # coefficients of residual r = data - fg/cal - T/cal on the fixed basis
        c=q['A_planck']**2; o=[1.]
        for a,n in (('amp_143','n_143'),('amp_217','n_217'),('amp_143x217','n_143x217')): o.append(-q[a]/c*s.lag(q[n]))
        return np.hstack([np.atleast_1d(v) for v in o])
    def coef_T(s,q): c=q['A_planck']**2; return -np.array([1,1,1,1/q['calTE'],1/q['calEE']])/c
    def set_theories(s,ts):
        """ts: list of theory-like dicts whose linear combinations will be used"""
        V=np.hstack([s.blocks(t) for t in ts]); s.nT=len(ts); s.Gtt=V.T@(s.L.covinv@V); s.Gtf=V.T@s.Cfix
    def chi2(s,q,w=None):
        w=np.ones(1) if w is None else w; a=s.coef_fix(q); b=np.outer(w,s.coef_T(q)).ravel()
        return a@s.Gff@a+2*b@s.Gtf@a+b@s.Gtt@b

class FastActLens:
    """ACT DR6 lensing chi2 as a quadratic form: the binned, corrected prediction is affine in (tt,te,ee,bb,pp)."""
    def __init__(s,lik): s.lik=lik; s.P=Provider(); s.d=lik.data['data_binned_clkk']; s.C=lik.data['cinv']
    def pred(s,t):
        import act_dr6_lenslike.act_dr6_lenslike as A
        s.P.t=t; c=s.P.get_Cl(ell_factor=False); l=c['ell']; k=s.lik
        return A.generic_lnlike(k.data,l,A.pp_to_kk(c['pp'],l),l,c['tt'],c['ee'],c['te'],c['bb'],k.trim_lmax,return_theory=True,do_norm_corr=not k.act_cmb_rescale,act_calib=k.act_calib,no_actlike_cmb_corrections=k.no_actlike_cmb_corrections)[1]
    def set_theories(s,ts):
        z={k:0*ts[0][k] for k in ('tt','te','ee','bb','pp')}; s.p0=s.pred(z); s.V=np.array([s.pred(t)-s.p0 for t in ts])
    def chi2(s,w=None): w=np.ones(1) if w is None else w; r=s.d-s.p0-w@s.V; return r@s.C@r

NUIS={'A_planck':(1.0,.0025,.9,1.1),'calTE':(1.,.01,.9,1.1),'calEE':(1.,.01,.9,1.1),'amp_143':(17.,3.,0,50),'amp_217':(11.,3.,0,50),'amp_143x217':(8.,3.,0,50),'n_143':(1.05,.3,0,5),'n_217':(1.6,.3,0,5),'n_143x217':(1.8,.3,0,5),
      'A_act':(1.,.003,.9,1.1),'P_act':(1.,.005,.9,1.1)}
GPRIOR={'A_planck':(1.,.0025),'calTE':(1.,.01),'calEE':(1.,.01),'A_act':(1.,.003)}
CS=['calTE','calEE','amp_143','amp_217','amp_143x217','n_143','n_217','n_143x217']
LIKS={ # key: (cobaya class, options, nuisance)
 'lowTT':('planck_2018_lowl.TT',{},['A_planck']),'lowEE':('planck_2018_lowl.EE',{},['A_planck']),'lowEEsroll2':('planck_2018_lowl.EE_sroll2',{},['A_planck']),
 'camspec':('planck_NPIPE_highl_CamSpec.TTTEEE',{},['A_planck']+CS),'pliklite':('planck_2018_highl_plik.TTTEEE_lite_native',{},['A_planck']),
 'actlens':('act_dr6_lenslike.ACTDR6LensLike',{'variant':'actplanck_baseline','lens_only':False},[]),
 'pr4lens':('planckpr4lensing.PlanckPR4Lensing',{},['A_planck']),'pr3lens':('planck_2018_lensing.native',{},['A_planck']),
 'actlite':('act_dr6_cmbonly.ACTDR6CMBonly',{},['A_act','P_act']),
 'planckcut':('act_dr6_cmbonly.PlanckActCut',{'dataset_params':{'use_cl':'tt te ee','lmin_cuts':'0 0 0','lmax_cuts':'1000 600 600'}},['A_planck']),
 'desi':('bao.desi_dr2.desi_bao_all',{},[]),'pantheonplus':('sn.pantheonplus',{},[]),'desy5':('sn.desy5',{},[]),'desdovekie':('sn.desdovekie',{},[]),'union3':('sn.union3',{},[])}
COMBO={'CMB':['lowTT','lowEE','camspec','actlens'],'P-ACT':['lowTT','lowEEsroll2','planckcut','actlite'],'P-ACT-L':['lowTT','lowEEsroll2','planckcut','actlite','actlens']}

class Likes:
    def __init__(s,keys,fast=True,smooth_lowE=True):
        import logging,warnings; warnings.simplefilter('ignore'); logging.disable(logging.WARNING)
        from cobaya.component import get_component_class
        s.prov=Provider(); s.keys=keys; s.o={}; s.act_ties='planckcut' in keys and 'actlite' in keys
        for k in keys:
            n,opt,_=LIKS[k]; cl=get_component_class(n,kind='likelihood'); ob=cl({**{a:b for a,b in cl.get_defaults().items() if a not in ('params','prior')},**opt},packages_path=PK,name=n,standalone=False)
            ob.provider=s.prov; s.o[k]=ob
        s.nuis=[]
        for k in keys:
            for q in LIKS[k][2]:
                if q not in s.nuis: s.nuis.append(q)
        if s.act_ties: s.nuis.remove('A_planck')   # P-ACT convention: A_planck = A_act
        s.fc=FastCamSpec(s.o['camspec']) if fast and 'camspec' in keys else None
        s.fl=FastActLens(s.o['actlens']) if fast and 'actlens' in keys else None
        s.smooth=smooth_lowE
        for k in ('lowEE','lowEEsroll2'):
            if k in keys: s.tab=getattr(s,'tab',{}); s.tab[k]=s.o[k].probEE
    def set_theories(s,ts):
        for f in (s.fc,s.fl):
            if f is not None: f.set_theories(ts)
    def full(s,q):
        q=dict(q)
        if s.act_ties: q['A_planck']=q['A_act']
        return q
    def _lowE(s,q,key):  # linear interpolation between table cells (stock code takes the cell value: a staircase)
        x=s.prov.t['ee'][2:30]/(q['A_planck']**2*1e-4)-.5; i=np.clip(np.floor(x).astype(int),0,s.tab[key].shape[0]-2); f=x-i; j=np.arange(28)
        return -2*((1-f)*s.tab[key][i,j]+f*s.tab[key][i+1,j]).sum()
    def chi2s(s,q,t,exact=False,w=None):
        """per-likelihood chi2 = -2 logL (cobaya normalisation). exact: stock cobaya everywhere."""
        q=s.full(q); s.prov.t=t; s.prov.p=q; o={}
        for k in s.keys:
            if k=='camspec' and s.fc is not None and not exact: o[k]=s.fc.chi2(q,w); continue
            if k=='actlens' and s.fl is not None and not exact: o[k]=s.fl.chi2(w); continue
            if k in('lowEE','lowEEsroll2') and s.smooth and not exact: o[k]=s._lowE(q,k); continue
            d={n:q[n] for n in LIKS[k][2]}
            if k=='camspec': d.update(use_fg_residual_model=0,cal0=1,cal2=1,amp_100=0,n_100=1)
            o[k]=-2*float(np.squeeze(s.o[k].logp(**d)))
        return o
    def prior(s,q): return sum(((q[n]-m)/e)**2 for n,(m,e) in GPRIOR.items() if n in s.nuis)

class Surrogate:
    """T(x)=T0+sum_i[a_i u_i + b_i u_i^2], u=(x-x0)/h"""
    def __init__(s,names,x0,h,t0,tp,tm):
        s.names=names; s.x0=np.array(x0); s.h=np.array(h); K=list(t0); s.K=K
        s.B=[t0]+[{k:(p[k]-m[k])/2 for k in K} for p,m in zip(tp,tm)]+[{k:(p[k]+m[k])/2-t0[k] for k in K} for p,m in zip(tp,tm)]
        s.M={k:np.array([b[k] for b in s.B]) for k in K}
    def w(s,x): u=(np.asarray(x)-s.x0)/s.h; return np.concatenate([[1.],u,u*u])
    def __call__(s,x): w=s.w(x); return {k:w@s.M[k] for k in s.K},w

def pool(nproc,threads):
    import multiprocessing as mp
    os.environ['OMP_NUM_THREADS']=str(threads); return mp.get_context('spawn').Pool(nproc)
P0={'100*theta_s':1.04175,'omega_b':0.02226,'omega_cdm':0.1185,'ln10^{10}A_s':3.05,'n_s':0.967,'tau_reio':0.058}
H0={'100*theta_s':3e-4,'omega_b':1.5e-4,'omega_cdm':1.2e-3,'ln10^{10}A_s':.014,'n_s':.004,'tau_reio':.007}

def minimise(L,pl,fixed,x0=P0,h=H0,class_dir=F+'/class_ref',iters=5,tol=.02,verbose=True,q0=None,xprior=None,bounds={}):
    """L: Likes; pl: pool; fixed: CLASS dict; x0,h: parameters to fit and FD steps. xprior(xdict)->extra chi2. returns result dict"""
    from scipy.optimize import minimize
    n=list(x0); x=np.array([x0[k] for k in n]); hh=np.array([h[k] for k in n]); q=np.array([NUIS[k][0] for k in L.nuis]) if q0 is None else np.array([q0[k] for k in L.nuis])
    sq=np.array([NUIS[k][1] for k in L.nuis]); mk=lambda v:{**fixed,**{k:float(a) for k,a in zip(n,v)}}; hist=[]; t_start=time.time()
    bd=[bounds.get(k,(None,None)) for k in n]
    for it in range(iters):
        jobs=[x]+[x+s*hh*e for s in (1,-1) for e in np.eye(len(n))]
        t0=time.time(); T=pl.starmap(theory,[(mk(v),class_dir) for v in jobs],chunksize=1)
        if any(t is None for t in T): raise RuntimeError('CLASS failure in stencil')
        tc=time.time()-t0
        S=Surrogate(n,x,hh,T[0],T[1:1+len(n)],T[1+len(n):])
        L.set_theories(S.B)
        def tot(y,parts=False):
            xx=x+hh*y[:len(n)]; qq=dict(zip(L.nuis,q+sq*y[len(n):])); t,w=S(xx); c=L.chi2s(qq,t,w=w); r=sum(c.values())+L.prior(qq)+(xprior(dict(zip(n,xx))) if xprior else 0)
            return (r,c) if parts else (r if np.isfinite(r) else 1e8)
        c0,p0=tot(np.zeros(len(n)+len(q)),True)
        b=[(None if l is None else (l-x[i])/hh[i],None if u is None else (u-x[i])/hh[i]) for i,(l,u) in enumerate(bd)]+[((NUIS[k][2]-q[i])/sq[i],(NUIS[k][3]-q[i])/sq[i]) for i,k in enumerate(L.nuis)]
        b=[((-6 if l is None else max(l,-6)),(6 if u is None else min(u,6))) if i<len(n) else (l,u) for i,(l,u) in enumerate(b)]
        y=np.zeros(len(b)); 
        for _ in range(3): r=minimize(tot,y,method='L-BFGS-B',bounds=b,options=dict(eps=1e-3,maxiter=400,maxfun=40000,ftol=1e-11,gtol=1e-4)); y=r.x
        dx=y[:len(n)]; cn=tot(y); hist.append((c0,cn)); x=x+hh*dx; q=q+sq*y[len(n):]
        if verbose: print(f'  it{it} (CLASS {tc:.0f}s) chi2 at centre {c0:.3f} -> surrogate min {cn:.3f}  max|step/h| {abs(dx).max():.2f}  t={time.time()-t_start:.0f}s',flush=True)
        if it and c0-cn<tol: break
    t=pl.starmap(theory,[(mk(x),class_dir)])[0]; qq=dict(zip(L.nuis,map(float,q))); c=L.chi2s(qq,t,exact=True)
    L.set_theories([t])
    cs=L.chi2s(qq,t); xd={k:float(v) for k,v in zip(n,x)}
    return dict(params=xd,nuis=qq,chi2=c,chi2_like_total=float(sum(c.values())),chi2_prior=float(L.prior(qq)),chi2_total=float(sum(c.values())+L.prior(qq)),chi2_total_smooth_lowE=float(sum(cs.values())+L.prior(qq)),derived=dict(zip(DER,map(float,t['der']))),history=hist,fixed=fixed,class_dir=class_dir,seconds=time.time()-t_start)
