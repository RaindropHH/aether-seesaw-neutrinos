import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json,glob,os,numpy as np
from scipy.interpolate import CubicSpline
from scipy.stats import norm,chi2
F=CROOT+'/'
R={os.path.basename(f)[:-5]:json.load(open(f)) for f in glob.glob(F+'fit_profiles/results/*.json')}
X=lambda n:R[n]['chi2_total_smooth_lowE']
def prof(d,m='c2'):
    P=[]
    for n,r in R.items():
        a=n.split('__')
        if a[0]==d and a[1]=='hm15' and a[2]==m and a[3][:4] not in('free','star','xfre'): P.append((r['params'].get('ae_c2') or r['c2'],r['chi2_total_smooth_lowE']))
    if m in('c2','m06+c2'): P.append((0,X(d+'__hm15__'+('massless' if m=='c2' else 'm06')+'__')))
    return np.array(sorted(P))
P0=json.load(open(F+'fit_posteriors/results.json')); BF=P0['lnB_vs_massless_c2_0']
for d in('CMB+desi','P-ACT-L+desi','CMB'):
    for m in('c2','m06+c2','A','B'):
        p=prof(d,m)
        if len(p)<4: continue
        g=np.linspace(p[0,0],p[-1,0],20001); v=CubicSpline(*p.T)(g); i=v.argmin(); T=[(g[v-v[i]<D].min()*1e3,g[v-v[i]<D].max()*1e3) for D in(1,2.71,4)]
        ref=X(d+'__hm15__massless__'); I=np.trapezoid(np.exp(-(v-ref)/2),g); D0=p[0,1]-v[i]
        print(d,m,'min %.2f at %.2f'%(v[i],g[i]*1e3),'ranges',[tuple(round(a,2) for a in t) for t in T],'Dchi2(first) %.2f one-sided p %.4f z %.2f  two-sided-equivalent z %.2f'%(D0,norm.sf(D0**.5),D0**.5,norm.isf(norm.sf(D0**.5)/2)),'| profile-likelihood lnB flat[0,.013] %.2f'%np.log(I/.013))
for d in BF: print(d,json.dumps({k:v for k,v in BF[d].items() if any(s in k for s in('0.013','pinned','c2=0'))},indent=0))
# AIC-type penalised comparison
for d in('CMB+desi','CMB','P-ACT-L+desi','CMB+desi+desdovekie','CMB+desi+pantheonplus'):
    m,b=X(d+'__hm15__massless__'),X(d+'__hm15__B__x=0.0001'); c=min(r['chi2_total_smooth_lowE'] for n,r in R.items() if n.startswith(d+'__hm15__c2__')); print(d,'AIC-massless: B(0 par) %+.2f, c2(1 par) %+.2f, B counted 1 par %+.2f'%(b-m,c-m+2,b-m+2))
C={}
for n in R: C[n]=R[n]
for d in('CMB+desi','P-ACT-L+desi'):
    for m in('massless__','c2__0.0025','B__x=0.0001'):
        r=R[d+'__hm15__'+m]; p=r['params']; h=r['derived']['H0']/100; ocb=(p['omega_b']+p['omega_cdm'])/h**2; s=r['derived']['sigma8']; print(d,m,'sigma8 %.4f CLASS Om %.4f S8 %.4f | omega_cb/h2 %.4f S8 %.4f'%(s,r['derived']['Omega_m'],s*(r['derived']['Omega_m']/.3)**.5,ocb,s*(ocb/.3)**.5))
