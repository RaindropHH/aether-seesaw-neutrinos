"""Job table. name = data|nl|model|coordinate . Each job: data keys, fixed CLASS inputs, extra free parameters (x0,h,bounds)."""
from proflib import *
from fitlib import BASE,PREC,NU,COMBO,P0,H0
DATA={'CMB+desi':COMBO['CMB']+['desi'],'CMB':COMBO['CMB'],'P-ACT-L+desi':COMBO['P-ACT-L']+['desi'],
 'CMB+desi+desdovekie':COMBO['CMB']+['desi','desdovekie'],'CMB+desi+pantheonplus':COMBO['CMB']+['desi','pantheonplus'],
 # variants used only to trace which data matter
 'CMB+desi-actlens':['lowTT','lowEE','camspec','desi'],'CMB+desi-lowTT':['lowEE','camspec','actlens','desi'],
 'CMB+desi:sroll2':['lowTT','lowEEsroll2','camspec','actlens','desi'],'CMB+desi:pr4lens':['lowTT','lowEE','camspec','pr4lens','desi'],
 'CMB+desi:pliklite':['lowTT','lowEE','pliklite','actlens','desi'],'P-ACT-L+desi:lowEE2018':['lowTT','lowEE','planckcut','actlite','actlens','desi'],
 'P-ACT-L':COMBO['P-ACT-L'],'P-ACT+desi':COMBO['P-ACT']+['desi']}
NL={'hm15':{},'halofit':{'non_linear':'halofit','hmcode_version':None},'hm20':{'hmcode_version':'2020'}}
J={}
def add(data,nl,model,coord='',fixed={},free={},start=None,h={}):
    """free: {name:(x0,h,(lo,hi))}; start: explicit starting point of the 6 parameters (convergence tests)"""
    n='|'.join((data,nl,model,coord)); fx={**BASE,**PREC['fit'],**NL[nl],**fixed}
    if 'actlite' in DATA[data]: fx['l_max_scalars']=9100
    if 'actlite' in DATA[data] and 'ae_mu0sq' in fx: fx.update({'l_max_ncdm':30,'ncdm_fluid_trigger_tau_over_tau_k':60.})
    J[n]=dict(name=n,data=data,keys=DATA[data],nl=nl,model=model,coord=coord,fixed={k:v for k,v in fx.items() if v is not None},free=free,start=start,h=h)
M0=NU['massless']; B=lambda m=.1:{'ae_mu0sq':m,'N_ncdm':1 if m>=.003 else 3}
c2free={'ae_c2':(2.5e-3,5e-4,(0,None))}
def m1(d,nl='hm15',c='',**k): add(d,nl,'m06',c,NU['m06'],**k)
def m2(d,nl='hm15',c='',**k): add(d,nl,'massless',c,M0,**k)
def m3(d,c2,nl='hm15'): add(d,nl,'c2','%g'%c2,{**M0,'ae_c2':c2})
def m3f(d,nl='hm15',c='free',**k): add(d,nl,'c2',c,M0,free=c2free,**k)
def b(d,x,nl='hm15',mu=.1,c=None,**k): add(d,nl,'B' if mu==.1 else 'mu0sq=%g'%mu,c or 'x=%g'%x,{**B(mu),'ae_x':x},**k)
D='CMB+desi'
m1(D);m2(D);m3f(D);b(D,1e-4)
for c in (5e-4,1e-3,1.5e-3,2e-3,2.5e-3,3e-3,3.5e-3,4e-3,5e-3,6e-3,7e-3,8.5e-3,1e-2): m3(D,c)
for x in (.1,.25,.4,1.,2.): b(D,x)
b(D,3.,h={'tau_reio':.003})  # small step: tau is driven close to its lower limit
add(D,'hm15','A','x=0.0001',{**B(0.),'ae_x':1e-4})
for c in (5e-4,1e-3,1.5e-3,2e-3,2.5e-3,3e-3,4e-3,5e-3): add(D,'hm15','A','%g'%c,{**B(0.),'ae_c2':c})
from aefit import c2crit
for mu in (0,.003,.01,.03,.05):
    if mu: b(D,1e-4,mu=mu)
    cc=c2crit(.02226,.1181,mu,N_ncdm=B(mu)['N_ncdm']); add(D,'hm15','mu0sq=%g'%mu if mu else 'A','xfree',B(mu),free={'ae_x':(2.6e-3/cc-1,4e-4/cc,(1e-4,None))})
for mu in (.2,.4):
    for x in (1e-4,.1): b(D,x,mu=mu)
for c in (1e-3,2e-3,3e-3,4e-3): add(D,'hm15','m06+c2','%g'%c,{**NU['m06'],'ae_c2':c})
add(D,'hm15','m06+c2','free',NU['m06'],free=c2free)
AL={'A_L':(1.05,.03,(.5,2))}; AS={'Alens_smooth':(1.05,.03,(.5,2))}
add(D,'hm15','massless+A_L','free',M0,free=AL); add(D,'hm15','massless+A_L(smoothing only)','free',M0,free=AS)
add(D,'hm15','m06+A_L','free',NU['m06'],free=AL)
add(D,'hm15','c2+A_L','free',M0,free={**c2free,'A_L':(1.,.03,(.5,2))}); add(D,'hm15','B+A_L','x=0.0001',{**B(),'ae_x':1e-4},free={'A_L':(1.,.03,(.5,2))})
# convergence: two other starting points, 2-3 sigma away in all parameters
S1={'100*theta_s':1.0410,'omega_b':.02262,'omega_cdm':.1215,'ln10^{10}A_s':3.085,'n_s':.977,'tau_reio':.075}; S2={'100*theta_s':1.0427,'omega_b':.0219,'omega_cdm':.1150,'ln10^{10}A_s':3.00,'n_s':.957,'tau_reio':.040}
for i,s in ((1,S1),(2,S2)):
    m1(D,c='start%d'%i,start=s); m2(D,c='start%d'%i,start=s); b(D,1e-4,c='start%d'%i,start=s)
    add(D,'hm15','c2','start%d'%i,M0,free={'ae_c2':((1.2e-3,4.5e-3)[i-1],5e-4,(0,None))},start=s)
for nl in ('halofit','hm20'): m1(D,nl);m2(D,nl);m3f(D,nl);b(D,1e-4,nl);b(D,1.,nl)
D='CMB'
m1(D);m2(D);m3f(D);b(D,1e-4)
for c in (1e-3,2e-3,3e-3,4e-3,5e-3,7e-3,1e-2): m3(D,c)
for x in (.1,.25,.4,1.): b(D,x)
for D in ('CMB+desi+desdovekie','CMB+desi+pantheonplus'):
    m1(D);m2(D);m3f(D);b(D,1e-4)
    for c in (1e-3,4e-3,5e-3): m3(D,c)
    for x in (.25,1.): b(D,x)
for D in ('CMB+desi-actlens','CMB+desi-lowTT','CMB+desi:sroll2','CMB+desi:pr4lens','CMB+desi:pliklite'): m1(D);m2(D);m3f(D);b(D,1e-4)
D='P-ACT-L+desi'
m1(D);m2(D);b(D,1e-4)
for c in (5e-4,1e-3,1.5e-3,2.5e-3,4e-3,6e-3): m3(D,c)
for x in (.25,1.): b(D,x)
add(D,'hm15','A','x=0.0001',{**B(0.),'ae_x':1e-4}); add(D,'hm15','massless+A_L','free',M0,free={'A_L':(1.,.03,(.5,2))})
D='P-ACT-L+desi:lowEE2018'
m2(D);b(D,1e-4)
for c in (1e-3,2.5e-3): m3(D,c)
for nl in ('halofit','hm20'): m2('P-ACT-L+desi',nl); b('P-ACT-L+desi',1e-4,nl); m3('P-ACT-L+desi',2.5e-3,nl)
# second pass
D='CMB+desi'
for x in (.1,.25): b(D,x,mu=.05)
ST={'100*theta_s':1.0425,'omega_b':.02224,'omega_cdm':.1183,'ln10^{10}A_s':2.978,'n_s':.960,'tau_reio':.027}  # mu0sq=.4: chi2 has a flat, low-tau direction; explicit start, small tau step
for x in (1e-4,.1): b(D,x,mu=.4,c='x=%g, small tau step'%x,start=ST,h={'tau_reio':.003})
b(D,3.,c='x=3, start2',start={**ST,'ln10^{10}A_s':2.965,'tau_reio':.022},h={'tau_reio':.003})
D='P-ACT+desi'
m2(D);b(D,1e-4);m3(D,1e-3);m3(D,2.5e-3)
# third pass: real fits at the interpolated Delta chi2 = 1 and 4 points; longer grids
for c in (3.9e-4,1.783e-3,4.546e-3,5.912e-3): m3('CMB+desi',c)
for d in ('CMB+desi+desdovekie','CMB+desi+pantheonplus'): m3(d,6.5e-3)
for c in (5.5e-3,7e-3): add('CMB+desi','hm15','m06+c2','%g'%c,{**NU['m06'],'ae_c2':c})
