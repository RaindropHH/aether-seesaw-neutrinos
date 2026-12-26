"""final_numbers.json = fitpart.json (build.py) + posterior, lensing, stability, local, BBN and literature numbers. Each block has 'source' (paths relative to cosmology/) and 'status'."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json,re
R=CROOT+'/'; L=lambda f:json.load(open(R+f)); O=L('final/fitpart.json'); rd=lambda x,n=4:float(f'{x:.{n}g}')
PO=L('fit_posteriors/results.json'); S8=L('final/s8check.json'); EX=L('fit_external/results.json'); SRC='fit_posteriors/results.json'
N={'_readme':{'what':'Single source of numbers for the paper. chi2 = -2 ln L + calibration priors, smooth low-l EE, real CLASS run (class_aether, tag aether-validated) at the final point, HMcode 2015 unless stated. Paths are relative to cosmology/',
 'data names':'<high-l>-<low-l EE>-<lensing>[+desi][+SN]: cam=CamSpec NPIPE, plik=Plik-lite PR3, pact=Planck cut+ACT DR6 lite; ee18=2018 SimAll, sr2=SRoll2; nolens/pr3/pr4/act (ACT DR6+Planck PR4). All use 2018 low-l TT. CMB+DESI = cam-ee18-act+desi ; CMB alone = cam-ee18-act ; P-ACT-L+DESI = pact-sr2-act+desi',
 'models':'m06: one .06 eV neutrino. massless: GR. c2: massless + free c2. m06+c2: .06 eV + free c2. B: delta=.01, mu0^2=.1 eV^2, c2=(1+1e-4) c2_crit. A: mu0^2=0; A bound: c2=(1+1e-4) c2_crit; A free: c2 free above the bound.',
 'units':'c2 dimensionless; masses eV','S8':'S8 uses the density that sources lensing: (omega_b+omega_cdm)/h^2 for massless and relic models; including the .06 eV neutrino where present'}}
KEY={C:n for C,n in (('cam-ee18-act+desi','CMB+DESI'),('cam-ee18-act','CMB alone'),('pact-sr2-act+desi','P-ACT-L+DESI'),('cam-ee18-act+desi+dovekie','CMB+DESI+DES-Dovekie'),('cam-ee18-act+desi+pantheon','CMB+DESI+Pantheon+'))}
N['main_table']={'source':'files listed per entry','data':{n:{'chi2':{m:v for m,v in O['fits'][d].items()},'differences':O['differences'][d]} for d,n in KEY.items()}}
N['likelihood_variants']={'source':'files listed per entry','data':{d:{'chi2':O['fits'][d],'differences':O['differences'].get(d)} for d in O['fits'] if d not in KEY},'ranges':O['ranges']}
N['c2_profiles']=O['c2_profile']; N['mprime_and_mu0sq_profiles']={'note':'mbar = mean m\' of the three species. Each upper limit is given with two interpolations [PCHIP, cubic]. Minimum taken within the family (for delta != .01: the delta=.01 family minimum, since all families meet at m\'->0). These are limits on m\'; the mu0^2 values hold only at the stated delta.',**O['mprime_profile']}
N['tension_CMB_DESI']=O['tension']; N['tension_PACTL_DESI']=O.get('tension_PACTL')
fp=L('fit_profiles/results.json')
N['chi2_split_CMB+DESI']={'source':'fit_profiles/results.json','data':fp['splits']['CMB+desi']}; N['chi2_split_P-ACT-L+DESI']={'source':'fit_profiles/results.json','data':fp['splits'].get('P-ACT-L+desi')}
nl={f['name']:f['chi2'] for f in fp['fits'] if f['nl'] in('halofit','hm20')}; N['nonlinear_variants']={'source':'fit_profiles/results.json','chi2':nl}
P=PO['posteriors']; q={}
for d in ('CMB+desi','P-ACT-L+desi','CMB'):
    for m in ('massless','m06','mnu','B'):
        k=d+'|'+m
        if k not in P: continue
        r=P[k]; c=r['flat']['c2']; e={'c2 flat prior':{a:rd(c[a]) for a in ('mean','sd','med','lo68','hi68','lo95','hi95','up95one')},'params (flat c2)':{a:{b:rd(r['flat'][a][b],5) for b in ('mean','sd','lo68','hi68','lo95','hi95')} for a in ('H0','Om','sigma8','tau','ns')}}
        e['params (flat c2)']['Om']['note']='CLASS Omega_m (critical density with G_cosmo, relics included)'
        if m!='B': e['c2 95% upper, log prior from 1e-13 / 1e-4']=[rd(r['log'][a]['up95']) for a in ('1e-13','0.0001')]; e['sigma for c2>0 (marginal likelihood)']=rd((2*max(r['lnLmax_over_L0'],0))**.5,3)
        else: e['c2 95% upper, log prior from crit']=rd(r['log']['c2']['up95one'])
        if m=='mnu': e['sum m_nu 95% upper: c2=0 / c2 free']=[rd(r['c2=0']['mnu']['up95one']),rd(r['flat']['mnu']['up95one'])]
        mm={'massless':'massless__c2free','m06':'m06__c2free','B':'B__c2free'}.get(m)
        if mm and mm in S8.get(d,{}): e['S8 (corrected definition) mean, sd']=[rd(a) for a in S8[d][mm]['S8']]
        q[k]=e
N['posteriors']={'source':SRC+' ; S8: final/s8check.json','data':q}
N['lnB_vs_GR_massless']={'source':SRC,'note':'B at fixed delta, mu0^2; no prior volume for them','data':{d:{k:round(v,2) for k,v in PO['lnB_vs_massless_c2_0'][d].items()} for d in ('CMB+desi','P-ACT-L+desi','CMB','P18','P18+pr3lens+jla+desy1')}}
z=PO['lnB_vs_massless_c2_0']; f=lambda d,a,b:round(z[d][a]-z[d][b],2)
Bf,Bl='B flat[0,0.013], c2<crit excluded','B log[0.0001,0.013], c2<crit excluded'
N['lnB_B_against_controls']={'source':SRC+' (differences)','data':{d:{'vs massless+c2, flat':f(d,Bf,'massless+c2 flat[0,0.013]'),'vs massless+c2, log[1e-4,.013]':f(d,Bl,'massless+c2 log[0.0001,0.013]'),'vs .06 eV+c2, flat':f(d,Bf,'m06+c2 flat[0,0.013]'),'vs .06 eV+c2, log[1e-4,.013]':f(d,Bl,'m06+c2 log[0.0001,0.013]'),'vs .06 eV LCDM: log[1e-4,.013]':f(d,Bl,'m06 (c2=0)'),'vs .06 eV LCDM: flat[crit,.013]':f(d,'B flat[crit,0.013]','m06 (c2=0)'),
  **({'vs .06 eV LCDM: c2 pinned at crit (most favourable choice)':f(d,'B with c2 pinned to crit (no free parameter)','m06 (c2=0)')} if 'B with c2 pinned to crit (no free parameter)' in z[d] else {}),'massless vs .06 eV':round(-z[d]['m06 (c2=0)'],2)} for d in z if Bf in z[d]}}
WL=['KiDS-Legacy','DES Y6 shear NLA','DES Y6 shear TATT','DES Y6 3x2pt','HSC Y3+DESI']; W={}
for d,o in S8.items():
    W[d]={m:{'S8':[rd(a) for a in v['S8']],'tension_sigma':{w:round(v[w]['tension_sigma'],2) for w in WL},**({'lnB_vs_GR_massless':{w:round(a,2) for w,a in v['lnB_vs_massless'].items()}} if 'lnB_vs_massless' in v else {})} for m,v in o.items()}
    W[d]['-2 dlnZ, B(c2 at crit) minus']={r:{w:round(-2*(o['B__c2crit'][w]['dlnZ']-o[r][w]['dlnZ']),2) for w in WL} for r in ('m06__c2=0','massless__c2=0','massless__c2free','m06__c2free')}
N['weak_lensing_S8']={'source':'final/s8check.json (final/s8check.py); published S8 values as in fit_external/results.md','published S8 (mean,+,-)':{'KiDS-Legacy 2503.19441':[.815,.016,.021],'DES Y6 shear NLA 2602.10065':[.798,.014,.015],'DES Y6 shear TATT 2602.10065':[.783,.019,.015],'DES Y6 3x2pt 2601.14559':[.789,.012,.012],'HSC Y3+DESI n(z) 2511.18134v5':[.804,.019,.018]},'note':'1D Gaussian S8 only, GR-based analyses, surveys overlap: alternatives, never add','data':W}
N['stability']={'source':'final/vecown.py (own recomputation), referee_physics/logs/vecbound.out, fit_external/results.json','khronon bound c2>':{'B':2.470e-3,'A':2.803e-4},'Einstein-aether vector bound for c1->0, c2>':{'B':3.485e-3,'A':3.584e-4},'smallest c1 at the khronon bound for growth<e':{'B':3.5e-4,'A':2.9e-5},'e-folds with c1=c14=2e-7 at the khronon bound':{'B':46,'A':13},'c2_crit vs delta at mu0sq=.1 and at fixed m\'':'referee_physics/logs/vecbound.out'}
N['bbn']={'source':'fit_external/results.json (bbn)','data':[{'c2':b['c2'],'rates':b['rates'],'Yp':round(b['Yp'],5),'1e5 D/H':round(b['DH'],3)} for b in EX['bbn'] if b['wb']==.02226],'measured (quoted in 2601.22239)':{'Yp':[.2458,.0013],'1e5 D/H':[2.513,.028]},'conclusion':'neither constraint nor preference'}
N['local_tests']={'source':'fit_external/results.md (d), fit_external/d1_ppn.py, referee_physics/alpha2.py','at':'c13=0, c14=2e-7, c2=2.47e-3','alpha1':-8e-7,'alpha2':-1.0e-7,'limits':{'alpha1':1e-4,'alpha2 solar spin':2.4e-7,'alpha2 used by Oost et al.':1e-7,'alpha2-hat solitary pulsars':1.6e-9},'c14 needed if weak-field pulsar formula held':3.2e-9,'spin-0 speed^2':1.2e4,'G_cosmo/G_N-1':-3.7e-3}
pub={}
for k in ('P18','P18+pr3lens','P18+pr3lens+pantheon+desy1','P18+pr3lens+jla+desy1','P18+pr3lens+desi','P18+pr3lens+oldbao','CMB+desi'):
    e={}
    for s in ('','|late'):
        for m in ('massless','mnu'):
            r=P.get(k+'|'+m+s)
            if r: e[m+(' late switch-on a=.01' if s else '')]={'flat mean,sd,95%':[rd(r['flat']['c2'][a]) for a in ('mean','sd','up95one')],'their log prior 95%':rd(r['log']['1e-13']['up95'])}
    pub[k]=e
N['published_limit_2005.14705']={'source':SRC+', fit_posteriors/results.md (b), fit_posteriors/papers/2005.14705','published 95% (log prior [-13,.1])':{'massless, with Pantheon':6.3e-4,'massless, with JLA':7.9e-4,'free m_nu':1.6e-3},'ours':pub,'status':'not reproduced with standard early switch-on; origin not established; neither excludes B nor may be called wrong'}
N['literature_2609.40176 (.06 eV, PPF fluid)']={'source':'fit_posteriors/papers/2609.40176/src/prl_glitch_gravity_v2.tex, table tab:sm_summary; lambda-1 = -(2/3) Omega_g','data':{'CMB-PR4+DESI DR2 (closest to ours)':{'Omega_g':[-.0062,.0031],'c2':[4.1e-3,2.1e-3],'sigma':2.0},'CMB-Hillik+DESI DR2':{'Omega_g':[-.0081,.0025],'c2':[5.4e-3,1.7e-3],'sigma':3.3},'CMB-Hillik+DESI DR2, c_s^2=1000':{'Omega_g':[-.0059,.0020],'c2':[3.9e-3,1.3e-3],'sigma':2.9},'CMB-Hillik+L-SPA+DESI DR2+Dovekie':{'Omega_g':[-.0073,.0022],'c2':[4.9e-3,1.5e-3],'sigma':3.3}},'their lnZ against LCDM: CMB+BAO / + lensing + SN':[3.2,1.1]}
X=O['fits']['cam-ee18-act+desi']['massless']['chi2']; ext={}
import sys; sys.path.insert(0,R+'final')
from finlib import get
for k in ('pact-sr2-act+desi|delta0.001 mbar19.0','pact-sr2-act+desi|delta0.059 mbar19.0','plik-ee18-nolens+desi|massless+A_L','plik-ee18-nolens+desi|mu0.05 bound','plik-ee18-nolens+desi|mu0.2 bound','cam-sr2-pr4+desi|mu0.1 vec','cam-ee18-act+desi|B S thermalised','pact-sr2-act+desi|B S thermalised','cam-ee18-act+desi|massless+Nur','cam-ee18-act+desi|massless+Omega_k','cam-ee18-act+desi|m06+Omega_k','cam-ee18-act+desi|mu0.1 vec','pact-sr2-act+desi|mu0.1 vec'):
    r=get(k); b=O['fits'][k.split('|')[0]]; ext[k]={'chi2':round(r['chi2_total_smooth_lowE'],2),'minus massless':round(r['chi2_total_smooth_lowE']-b['massless']['chi2'],2),'minus B':round(r['chi2_total_smooth_lowE']-b['B']['chi2'],2),'file':r['file'].replace(R,'')}
N['extra_fits']={'note':'mu0.1 vec = B with c2 at the Einstein-aether vector bound 3.49e-3; B S thermalised: approximate model (Delta N=.14, m\' 10% smaller)','data':ext}
N['parameter_counting']={'note':'chi2 minus GR massless + 2 per extra parameter (AIC). B has 0 fitted extra parameters, but c2, mu0^2 and delta were set by hand: 1 counted = c2 only, 3 counted = all','data':{n:{**{'massless+c2 (1)':round(O['differences'][d]['c2-massless']+2,2),'.06 eV (0)':O['differences'][d]['m06-massless'],'.06 eV+c2 (1)':round(O['fits'][d]['m06+c2']['chi2']-O['fits'][d]['massless']['chi2']+2,2)},**{'B, %d counted'%i:round(O['differences'][d]['B-massless']+2*i,2) for i in (0,1,3)}} for d,n in KEY.items()}}
N['stock_likelihood_cross_check']={'source':'referee_numbers/summary.json (Py-BOBYQA, stock cobaya likelihoods, no surrogate)','data':L('referee_numbers/summary.json')}
N['verdict']=open(R+'final/verdict.txt').read().strip().split(chr(10))
json.dump(N,open(R+'final/final_numbers.json','w'),indent=1,default=float); print('blocks',len(N),'bytes',len(json.dumps(N)))
# every file named must exist
import os; bad=[]
def walk(o):
    if isinstance(o,dict):
        for k,v in o.items():
            if k=='file' and isinstance(v,str) and '*' not in v and ' ' not in v.replace('x=','') and not os.path.exists(R+v): bad.append(v)
            walk(v)
    elif isinstance(o,list): [walk(v) for v in o]
walk(N); print('missing files',bad)
