"""fits of the resolution stage: fitlib + ae_x + z_reio guard + early stop (as fit_profiles/proflib.py), own log folder"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import os,sys,re,json,glob,time,inspect
import numpy as np
R=CROOT; HERE=R+'/final'
for p in (R+'/setup',R+'/validation',HERE):
    if p not in sys.path: sys.path.insert(0,p)
import fitlib,aefit
_s=inspect.getsource(fitlib.minimise); _n=_s.replace('if it and c0-cn<tol: break','if (it and c0-cn<tol) or abs(dx).max()<.6: break'); assert _n!=_s
exec(compile(_n,'minimise_earlystop','exec'),fitlib.__dict__)
_T0=fitlib.theory; AE=R+'/class_aether'
def theory(par,class_dir=AE):
    p=aefit.convert(par); t=_T0(p,class_dir)
    for e in (1e-9,1e-8,1e-7,1e-6):
        if t is None or (np.isfinite(t['der'][5]) and t['der'][5]>.5): break
        open(HERE+'/logs/zreio_failures.txt','a').write(repr(p)+chr(10)); t=_T0({**p,'omega_b':p['omega_b']*(1+e)},class_dir)
    else: t=None
    return t
def install(): fitlib.theory=theory; os.environ['PYTHONPATH']=':'.join((R+'/setup',R+'/validation',HERE))
"""job table: name=data|model"""
from fitlib import BASE,PREC,NU,COMBO,P0,H0
PA=['planckcut','actlite']; D={}
HL={'cam':['camspec'],'plik':['pliklite']}; EE={'ee18':['lowEE'],'sr2':['lowEEsroll2']}; LE={'nolens':[],'pr3':['pr3lens'],'pr4':['pr4lens'],'act':['actlens']}
for h,a in HL.items():
    for e,b in EE.items():
        for l,c in LE.items(): D['%s-%s-%s+desi'%(h,e,l)]=['lowTT']+b+a+c+['desi']
for e,b in EE.items():
    for l,c in LE.items(): D['pact-%s-%s+desi'%(e,l)]=['lowTT']+b+PA+c+['desi']
D['cam-ee18-act']=COMBO['CMB']; D['pact-sr2-act']=COMBO['P-ACT-L']
D['cam-ee18-act+desi+dovekie']=COMBO['CMB']+['desi','desdovekie']; D['cam-ee18-act+desi+pantheon']=COMBO['CMB']+['desi','pantheonplus']
M=NU['massless']; MB=lambda m,**k:{'ae_mu0sq':m,'N_ncdm':1 if m>=.003 else 3,**k}
C2={'ae_c2':(2.8e-3,5e-4,(0,None))}; C6={'ae_c2':(4.3e-3,5e-4,(0,None))}; AL={'A_L':(1.05,.03,(.5,2))}
def XF(m,c,de=.01):
    cc=aefit.c2crit(.02226,.1181,m,de,N_ncdm=MB(m)['N_ncdm']); return {'ae_x':(max(c/cc-1,.05),4e-4/cc,(1e-4,None))}
X4={'ae_x':1e-4}
MOD={'m06':(NU['m06'],{}),'massless':(M,{}),'c2':(M,C2),'m06+c2':(NU['m06'],C6),'B':(MB(.1,**X4),{}),'A bound':(MB(0.,**X4),{}),'A free':(MB(0.),XF(0.,2.8e-3)),'m06+A_L':(NU['m06'],AL),'massless+A_L':(M,AL)}
for m in (.003,.01,.03,.05): MOD['mu%g free'%m]=(MB(m),XF(m,2.4e-3))
for m in (.03,.05,.07,.15,.2): MOD['mu%g bound'%m]=(MB(m,**X4),{})
def mu_of(mbar,de):
    from scipy.optimize import brentq
    return brentq(lambda u:aefit.mprime(u,de).mean()-mbar,0,20)
MPB=float(aefit.mprime(.1).mean())
for de in (1e-3,.03,.059):
    for mb in (.015,.019,MPB,.026,.029): MOD['delta%g mbar%.1f'%(de,mb*1e3)]=({'ae_mu0sq':mu_of(mb,de),'ae_delta':de,'N_ncdm':1,**X4},{})
for mb in (.019,.026,.029): MOD['delta0.01 mbar%.1f'%(mb*1e3)]=({'ae_mu0sq':mu_of(mb,.01),'N_ncdm':1,**X4},{})
# existing fits (other folders) under the same names, so nothing is refitted
EXT={}
def ex(d,m,f): EXT[d+'|'+m]=R+'/'+f
_q={'cam-ee18-act+desi':'CMB+desi','cam-ee18-act':'CMB','cam-ee18-nolens+desi':'CMB+desi-actlens','cam-sr2-act+desi':'CMB+desi_sroll2','cam-ee18-pr4+desi':'CMB+desi_pr4lens','plik-ee18-act+desi':'CMB+desi_pliklite',
 'pact-sr2-act+desi':'P-ACT-L+desi','pact-ee18-act+desi':'P-ACT-L+desi_lowEE2018','pact-sr2-nolens+desi':'P-ACT+desi','cam-ee18-act+desi+dovekie':'CMB+desi+desdovekie','cam-ee18-act+desi+pantheon':'CMB+desi+pantheonplus'}
_m={'m06':'m06__','massless':'massless__','c2':'c2__free','m06+c2':'m06+c2__free','B':'B__x=0.0001','A bound':'A__x=0.0001','A free':'A__xfree','m06+A_L':'m06+A_L__free','massless+A_L':'massless+A_L__free',
 **{'mu%g free'%m:'mu0sq=%g__xfree'%m for m in (.003,.01,.03)},**{'mu%g bound'%m:'mu0sq=%g__x=0.0001'%m for m in (.03,.05,.2)}}
for d,a in _q.items():
    for m,b in _m.items():
        f='fit_profiles/results/%s__hm15__%s.json'%(a,b)
        if os.path.exists(R+'/'+f): ex(d,m,f)
_r='referee_physics/results/'
for m,f in (('massless','massless'),('B','B'),('c2','c2'),('m06','m06')): ex('cam-sr2-pr4+desi',m,_r+'CMBsr+pr4+desi_%s.json'%f)
ex('cam-ee18-act','massless+A_L',_r+'CMB_massless+A_L.json')
for m in ('.05','.07'): ex('pact-sr2-act+desi','mu0%s bound'%m,_r+'P-ACT-L+desi_mu%s_x=1e-4.json'%m)
ex('pact-sr2-act+desi','mu0.01 free',_r+'P-ACT-L+desi_mu.01_xfree.json')
fn=lambda n:HERE+'/results/'+re.sub(r'[^A-Za-z0-9.+=_-]','_',n.replace('|','__'))+'.json'
def get(n):
    f=fn(n) if os.path.exists(fn(n)) else EXT.get(n)
    if f is None or not os.path.exists(f): return None
    r=json.load(open(f)); r['file']=f; return r
J=[]
def add(ds,ms):
    for d in ds:
        for m in ms:
            n=d+'|'+m
            if n not in J and n not in EXT: J.append(n)
P='pact-sr2-act+desi'; C='cam-ee18-act+desi'
add([P],['m06+c2','c2','A free','mu0.03 free','mu0.05 free','mu0.15 bound','m06+A_L'])
add(['pact-sr2-pr4+desi','pact-ee18-act+desi','pact-sr2-nolens+desi','pact-ee18-pr4+desi','pact-ee18-nolens+desi'],['massless','B','c2','m06+c2','m06']); add(['pact-sr2-act'],['massless','B','c2','m06+c2','m06']); add([P],['mu0.2 bound','mu0.03 bound'])
add(['cam-sr2-pr4+desi'],['m06+c2','mu0.01 free','mu0.03 free','mu0.05 bound','mu0.07 bound','A bound','A free','B','c2','massless'])
add([C],[m for m in MOD if m.startswith('delta')])
add(['cam-ee18-act','cam-ee18-act+desi+dovekie','cam-ee18-act+desi+pantheon','cam-ee18-pr4+desi','cam-sr2-act+desi','cam-ee18-nolens+desi'],['m06+c2'])
add(['cam-%s-%s+desi'%(e,l) for e in EE for l in LE]+['plik-%s-%s+desi'%(e,l) for e in EE for l in LE],['massless','B','c2','m06+c2','m06'])
add(['cam-ee18-act','cam-ee18-act+desi+dovekie','cam-ee18-act+desi+pantheon'],['A bound','A free']); add([C],['mu0.07 bound'])
# second list (jobs named J2): replacements for free-x fits whose stencil crossed the stability bound, vector-bound family, second starts, delta check with P-ACT-L
S2={'100*theta_s':1.0425,'omega_b':.0220,'omega_cdm':.1160,'ln10^{10}A_s':3.01,'n_s':.960,'tau_reio':.045}
for m in (.03,.05): 
    for x in (.1,.25): MOD['mu%g x=%g'%(m,x)]=(MB(m,ae_x=x),{})
for m,x in ((.03,.3465),(.05,.3699),(.07,.3868),(.1,.4112),(.15,.4415)): MOD['mu%g vec'%m]=(MB(m,ae_x=x),{})   # x of the c1->0 vector bound, referee_physics/logs/vecbound.out (.07: interpolated)
MOD['A vec']=(MB(0.,ae_x=.2787),{})
for m in ('.05','.15'): ex(C,'mu0%s vec'%m,_r+'CMB+desi_mu%s_vec.json'%m)
ex(C,'mu0.1 vec',_r+'CMB+desi_B_vec.json'); ex(P,'mu0.1 vec',_r+'P-ACT-L+desi_B_vec.json')
for a,b in (('B S thermalised','B_S_thermalised'),('massless+Nur','massless+Nur'),('massless+Omega_k','massless+Omega_k'),('m06+Omega_k','m06+Omega_k')): ex(C,a,_r+'CMB+desi_%s.json'%b)
ex(P,'B S thermalised',_r+'P-ACT-L+desi_B_S_thermalised.json')
for k in ('m06+c2','c2','B'): MOD[k+' start2']=MOD[k]
J2=[]
def add2(d,ms): J2.extend(d+'|'+m for m in ms if d+'|'+m not in EXT)
add2(P,['m06+c2 start2','mu0.03 bound','mu0.03 x=0.25','mu0.05 x=0.1','mu0.05 vec','mu0.07 vec','delta0.001 mbar19.0','delta0.059 mbar19.0'])
SP='cam-sr2-pr4+desi'; add2(SP,['mu0.03 bound','mu0.03 x=0.25','mu0.1 vec','c2 start2','B start2','m06+c2 start2']); add2(C,['mu0.07 vec','m06+c2 start2'])
QN='plik-ee18-nolens+desi'; add2(QN,['c2 start2','B start2','massless+A_L','mu0.05 bound','mu0.2 bound'])   # B beats massless+c2 here: confirm and trace
