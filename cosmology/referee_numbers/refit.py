"""Independent refit: cobaya Model (stock classy wrapper + stock likelihoods, incl. stock low-l EE table) + Py-BOBYQA on a real CLASS run at every step.
No fitlib, no surrogate, no compressed likelihood. Nuisance parameters profiled at every cosmology by Newton steps on the stock likelihoods.
usage: refit.py <data> <model> <seed>"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,os,json,time,logging
sys.path.insert(0,CROOT+'/validation')
import numpy as np, pybobyqa
from cobaya.model import get_model
F=CROOT; H=F+'/referee_numbers'
data,model,seed=sys.argv[1],sys.argv[2],int(sys.argv[3]); tag=f'{data}__{model}__s{seed}'; out=f'{H}/out/{tag}.json'; os.makedirs(H+'/out',exist_ok=True)
if os.path.exists(out): sys.exit()
TT,EE,SR,CS,PL='planck_2018_lowl.TT','planck_2018_lowl.EE','planck_2018_lowl.EE_sroll2','planck_NPIPE_highl_CamSpec.TTTEEE','planck_2018_highl_plik.TTTEEE_lite_native'
ACTL=('act_dr6_lenslike.ACTDR6LensLike',{'variant':'actplanck_baseline','lens_only':False}); D=('bao.desi_dr2.desi_bao_all',None); PR4=('planckpr4lensing.PlanckPR4Lensing',None); PR3=('planck_2018_lensing.native',None)
CUT=('act_dr6_cmbonly.PlanckActCut',{'dataset_params':{'use_cl':'tt te ee','lmin_cuts':'0 0 0','lmax_cuts':'1000 600 600'}}); LITE=('act_dr6_cmbonly.ACTDR6CMBonly',None)
n=lambda s:(s,None)
DATA={'main':[n(TT),n(EE),n(CS),ACTL,D],'main_pr4':[n(TT),n(EE),n(CS),PR4,D],'main_pr3':[n(TT),n(EE),n(CS),PR3,D],
 'plik_act':[n(TT),n(EE),n(PL),ACTL,D],'plik_pr4':[n(TT),n(EE),n(PL),PR4,D],'plik_pr3':[n(TT),n(EE),n(PL),PR3,D],
 'main_sr_pr4':[n(TT),n(SR),n(CS),PR4,D],'plik_sr_pr4':[n(TT),n(SR),n(PL),PR4,D],'pact':[n(TT),n(SR),CUT,LITE,ACTL,D],'main_nodesi_pr4':[n(TT),n(EE),n(CS),PR4]}
L=DATA[data]; act=data=='pact'; cam=any(k==CS for k,_ in L)
ex={'non_linear':'hmcode','hmcode_version':'2015','P_k_max_1/Mpc':1.,'l_max_scalars':9100 if act else 4000,'l_logstep':1.025,'l_linstep':20,'l_max_g':40,'l_max_ur':35,'l_max_pol_g':60,'ur_fluid_approximation':2,'ur_fluid_trigger_tau_over_tau_k':130.,'radiation_streaming_approximation':2,'radiation_streaming_trigger_tau_over_tau_k':240.}
if model in('massless','c2'): ex['N_ur']=3.044
if model=='m06': ex.update(N_ur=2.0308,N_ncdm=1,m_ncdm=.06)
if model=='B':
    ex.update(ae_mu0sq=.1,N_ncdm=1)
    if act: ex.update(l_max_ncdm=30,ncdm_fluid_trigger_tau_over_tau_k=60.)
C0={'thx':1.0418,'omega_b':.0223,'omega_cdm':.1180,'logA':3.04,'n_s':.968,'tau_reio':.055}
BD={'thx':(1.03,1.05),'omega_b':(.02,.025),'omega_cdm':(.10,.14),'logA':(2.7,3.4),'n_s':(.9,1.05),'tau_reio':(.005,.15)}
if model=='c2': C0['ae_c2']=2.5e-3; BD['ae_c2']=(0.,.02)
P={k:{'prior':{'min':a,'max':b}} for k,(a,b) in BD.items()}; P['thx']['drop']=P['logA']['drop']=True; P['ln10^{10}A_s']={'value':'lambda logA: logA','derived':False}; P['100*theta_s']={'value':'lambda thx: thx','derived':False}; P.update({q:{'derived':True} for q in('H0','sigma8','Omega_m','z_reio')})
if model=='B':
    from aefit import c2crit
    P['ae_c2']={'value':lambda omega_b,omega_cdm: (1+1e-4)*c2crit(omega_b,omega_cdm,.1,.01,1)}
NU0={'A_planck':(1.,.0025,.0025)}
if cam: NU0.update(calTE=(1.,.01,.01),calEE=(1.,.01,.01),amp_143=(17.,3.,0),amp_217=(11.,3.,0),amp_143x217=(8.,3.,0),n_143=(1.05,.3,0),n_217=(1.6,.3,0),n_143x217=(1.8,.3,0))
if act: P['A_planck']={'value':'lambda A_act: A_act'}; NU0={'A_act':(1.,.003,.003),'P_act':(1.,.005,0)}
info={'packages_path':(F+'/packages'),'theory':{'classy':{'path':F+'/class_aether','extra_args':ex,'stop_at_error':False}},'likelihood':dict(L),'params':P,'debug':False}
logging.disable(logging.INFO)
if act:
    for k in NU0: P[k]={'prior':{'min':.9,'max':1.1}}   # gaussian calibration prior is added by hand below
m=get_model(info); names=list(m.parameterization.sampled_params()); cn=list(C0); nn=list(NU0); LN=list(m.likelihood)
import classy; assert 'class_aether' in classy.__file__,classy.__file__
q=np.array([NU0[k][0] for k in nn]); sq=np.array([NU0[k][1] for k in nn]); pr=lambda q:sum(((v-1)/NU0[k][2])**2 for k,v in zip(nn,q) if NU0[k][2])
ie=[i for i,k in enumerate(LN) if 'lowl.EE' in k][0]; st={'n':0,'nl':0,'H':None,'q':q,'best':1e30,'bad':0}
def ll(x,q,der=False):
    p={**dict(zip(cn,map(float,x))),**dict(zip(nn,map(float,q)))}; st['nl']+=1
    r=m.loglikes(p,as_dict=False,return_derived=der); a=-2*np.asarray(r[0] if der else r,float); return (a,r[1]) if der else a
def f(x):
    st['n']+=1; g=lambda q:(lambda a:(a.sum()-a[ie]+pr(q)))(ll(x,q))
    q=st['q'].copy(); k=len(q); c=ll(x,q)
    if not np.isfinite(c).all(): st['bad']+=1; return 1e6
    for it in range(8 if st['n']>1 else 12):
        f0=g(q); fp=np.array([g(q+.5*sq*e) for e in np.eye(k)]); fm=np.array([g(q-.5*sq*e) for e in np.eye(k)]); G=(fp-fm); Hd=4*(fp+fm-2*f0)
        if st['H'] is None or (st['n']==1 and it<6):
            H=np.diag(Hd)
            for i in range(k):
                for j in range(i): ei,ej=np.eye(k)[i],np.eye(k)[j]; H[i,j]=H[j,i]=4*(g(q+.5*sq*(ei+ej))-fp[i]-fp[j]+f0)
            w,V=np.linalg.eigh(H); H=V@np.diag(np.maximum(w,1e-7*w.max()))@V.T; st['H']=H
        d=-np.linalg.solve(st['H'],G); d=np.clip(d,-3,3); t=1.
        while t>.05 and g(np.maximum(q+t*sq*d,1e-3))>f0+1e-9: t/=2
        if t<=.05: break
        q1=np.maximum(q+t*sq*d,1e-3); f1=g(q1); q=q1
        if f0-f1<1e-4: break
    a,der=ll(x,q,True); v=a.sum()+pr(q); zre=der[list(m.derived_params if hasattr(m,'derived_params') else m.parameterization.derived_params()).index('z_reio')]
    if zre<.5: st['bad']+=1; log(f'ZREIO FAULT x={x.tolist()}'); return 1e6
    st['q']=q
    if v<st['best']: st.update(best=v,bx=x.copy(),bq=q.copy(),ba=a,bd=dict(zip(m.parameterization.derived_params(),map(float,der))))
    log(f"{st['n']} {v:.4f} best {st['best']:.4f} nl {st['nl']} {time.time()-t0:.0f}s"); return v
def log(s): print(s,flush=True)
z=np.load(f"{F}/fit_posteriors/chains/{'P-ACT-L' if act else 'CMB'}+desi__massless__c2free.npz"); X=z['X']  # chain only used to whiten the axes
A=np.cov(X[:,:len(cn)].T); xm0=np.array([C0[k] for k in cn]); s=np.sqrt(np.diag(A))
assert abs(X[:,0].mean()-1.0418)<.005 and abs(X[:,5].mean()-.055)<.01,X.mean(0)
W=np.linalg.cholesky(A); rng=np.random.default_rng(seed); u0=rng.normal(size=len(cn)); u0*=(2.5 if seed<10 else 1.)/np.linalg.norm(u0)*np.sqrt(len(cn)/6)
lo=np.array([BD[k][0] for k in cn]); hi=np.array([BD[k][1] for k in cn]); clipx=lambda u:np.clip(xm0+W@u,lo,hi)
def pen(u): x=xm0+W@u; b=np.sum(((x-np.clip(x,lo,hi))/s)**2); return f(clipx(u))+10*b
t0=time.time(); H=F+'/referee_numbers'
r=pybobyqa.solve(pen,u0,rhobeg=.8,rhoend=.03,maxfun=130,objfun_has_noise=False,seek_global_minimum=False,do_logging=False,print_progress=False)
log('phase1 %s nf %d'%(r.msg,r.nf)); v1=st['best']
u1=np.linalg.solve(W,st['bx']-xm0); r2=pybobyqa.solve(pen,u1,rhobeg=.35,rhoend=.03,maxfun=60,do_logging=False)   # restart: rules out a stuck trust region
# final polish of the nuisances at the best point with a different algorithm
x=st['bx']; g=lambda y:(lambda q,a:a.sum()-a[ie]+pr(q))(st['bq']+sq*y,ll(x,st['bq']+sq*y)); g0=g(np.zeros(len(nn))); rn=pybobyqa.solve(g,np.zeros(len(nn)),rhobeg=.3,rhoend=1e-3,maxfun=300,do_logging=False)
# smooth low-l EE at the best point, own implementation
import cobaya; EEo=m.likelihood[LN[ie]]; ll(x,st['bq']); cl=EEo.provider.get_Cl(ell_factor=True)['ee']; Ap=st['bq'][0]; y=cl[2:30]/Ap**2/1e-4-.5; i=np.floor(y).astype(int).clip(0); fr=y-i; j=np.arange(28); T=EEo.probEE; sm=-2*((1-fr)*T[i,j]+fr*T[i+1,j]).sum()
O=dict(data=data,model=model,seed=seed,chi2_stock=st['best'],chi2_smooth=st['best']-st['ba'][ie]+sm,phase1=v1,restart_gain=v1-st['best'],nuis_polish_gain=g0-rn.f,ncls=st['n'],bad=st['bad'],params=dict(zip(cn,map(float,x))),nuis=dict(zip(nn,map(float,st['bq']))),chi2={**dict(zip(LN,map(float,st['ba']))),'prior':float(pr(st['bq']))},derived=st['bd'],start=dict(zip(cn,map(float,clipx(u0)))),msg=[r.msg,r2.msg],seconds=time.time()-t0,class_file=classy.__file__)
json.dump(O,open(out,'w'),indent=1,default=float); log('DONE '+json.dumps({k:O[k] for k in('chi2_stock','chi2_smooth','restart_gain','nuis_polish_gain','ncls')}))
