"""tables from results/*.json -> results.json and tables.md (results.md = hand-written summary + these tables)"""
import os; os.environ['OMP_NUM_THREADS']='1'
from table import *; from scipy.interpolate import CubicSpline
O=rows(); order=list(__import__('jobs').J); O.sort(key=lambda r:order.index(r['name']) if r['name'] in order else 999); T=[]
def get(d,m,c='',nl='hm15'):
    x=[r for r in O if (r['data'],r['nl'],r['model'],r['coord'])==(d,nl,m,c)]; return x[0] if x else None
def best(d,m,nl='hm15'):  # lowest of all fits of a one-parameter family (c2 profile)
    x=[r for r in O if (r['data'],r['nl'],r['model'])==(d,nl,m)]; return min(x,key=lambda r:r['chi2']) if x else None
def prof(d,m):
    base={'c2':'massless','m06+c2':'m06'}.get(m); P=[(r['c2'],r['chi2']) for r in O if r['data']==d and r['nl']=='hm15' and r['model']==m and r['coord'] not in('free','xfree','start1','start2')]
    if base: P.append((0,get(d,base)['chi2']))
    x,y=np.array(sorted(P)).T; g=np.linspace(x[0],x[-1],40001); v=CubicSpline(x,y)(g); i=v.argmin(); o={'c2_min':g[i],'chi2_min':v[i],'points':len(x),'chi2_at_first_point_minus_min':y[0]-v[i],'first_point_c2':x[0]}
    for D in (1,2.71,4):
        lo=np.where(v[:i+1]-v[i]>D)[0]; hi=np.where(v[i:]-v[i]>D)[0]; o['dchi2=%g'%D]=[g[lo[-1]] if len(lo) else None,g[i+hi[0]] if len(hi) else None]
    return o
def tab(title,head,rowsx): T.append('\n### '+title+'\n\n| '+' | '.join(head)+' |\n|'+'---|'*len(head)); [T.append('| '+' | '.join(str(x) for x in r)+' |') for r in rowsx]
f2=lambda v:'-' if v is None else '%.2f'%v
sg=lambda v:'-' if v is None else '%+.2f'%v
e3=lambda v:'-' if v is None else '%.2f'%(1e3*v)
D0='CMB+desi'; MAIN=[('CMB+desi','CMB+DESI'),('CMB','CMB alone'),('P-ACT-L+desi','P-ACT-L+DESI'),('CMB+desi+desdovekie','CMB+DESI+DES-Dovekie'),('CMB+desi+pantheonplus','CMB+DESI+Pantheon+')]
TR=[('CMB+desi','baseline'),('CMB+desi-actlens','no lensing likelihood'),('CMB+desi:pr4lens','Planck PR4 lensing instead of ACT DR6+PR4'),('CMB+desi-lowTT','no low-l TT'),('CMB+desi:sroll2','SRoll2 low-l EE instead of 2018'),('CMB+desi:pliklite','Plik-lite PR3 instead of CamSpec NPIPE'),('CMB','no DESI'),('P-ACT-L+desi','P-ACT-L+DESI (SRoll2 EE)'),('P-ACT-L+desi:lowEE2018','P-ACT-L+DESI with 2018 low-l EE'),('P-ACT+desi','P-ACT+DESI, no lensing likelihood')]
def line(d,n,nl='hm15'):
    a,b,c,B=get(d,'m06','',nl),get(d,'massless','',nl),best(d,'c2',nl),get(d,'B','x=0.0001',nl); z=lambda x,y:sg(x['chi2']-y['chi2']) if x and y else '-'
    return [n,f2(a['chi2']) if a else '-',f2(b['chi2']),f2(c['chi2']),e3(c['c2']),f2(B['chi2']),z(a,b),z(c,b),z(B,b),z(B,c),z(B,a)]
H=['data','chi2 .06 eV','chi2 massless','chi2 massless+c2','its c2 /1e-3','chi2 B at bound','.06-massless','c2-massless','B-massless','B-(c2)','B-.06 eV']
tab('Main table (B at x=1e-4)',H,[line(d,n) for d,n in MAIN])
tab('Which data (B at x=1e-4)',H,[line(d,n) for d,n in TR])
tab('Non-linear model',H,[line(d,n+', '+q,nl) for d,n in (MAIN[0],MAIN[2]) for nl,q in (('hm15','HMcode 2015'),('halofit','Halofit'),('hm20','HMcode 2020')) if get(d,'massless','',nl)])
P={}
for d,n in MAIN: P[d+'|c2']=prof(d,'c2')
P['CMB+desi|A']=prof(D0,'A'); P['CMB+desi|m06+c2']=prof(D0,'m06+c2')
tab('c2 profile (spline through real fits)',['profile','c2 min /1e-3','chi2 min','Dchi2=1','Dchi2=2.71','Dchi2=4','chi2(lowest c2)-min'],[[k.replace('|',', '),e3(v['c2_min']),f2(v['chi2_min']),' .. '.join(e3(x) for x in v['dchi2=1']),' .. '.join(e3(x) for x in v['dchi2=2.71']),' .. '.join(e3(x) for x in v['dchi2=4']),'%.2f at %s'%(v['chi2_at_first_point_minus_min'],e3(v['first_point_c2']))] for k,v in P.items()])
r0={d:get(d,'massless')['chi2'] for d,_ in MAIN}
tab('All c2 / x points, chi2 minus GR massless',['data','model','point: Dchi2'],[[n,m,'; '.join('%s: %+.2f'%(e3(r['c2']),r['chi2']-r0[d]) for r in sorted([r for r in O if (r['data'],r['nl'],r['model'])==(d,'hm15',m) and not r['coord'].startswith('start')],key=lambda r:r['c2']))] for d,n in MAIN for m in ('c2','B','A','m06+c2') if any((r['data'],r['nl'],r['model'])==(d,'hm15',m) for r in O)])
mu=[]; 
for m in (0,.003,.01,.03,.05,.1,.2,.4):
    R=[r for r in O if r['data']==D0 and r['nl']=='hm15' and r['mu0sq']==m and '+A_L' not in r['model'] and not r['coord'].startswith('start')]; a=min((r for r in R if abs(r['x']-1e-4)<1e-6),key=lambda r:r['chi2']); b=min(R,key=lambda r:r['chi2']); mu.append([m,e3(a['c2']),f2(a['chi2']),sg(a['chi2']-r0[D0]),e3(b['c2']),'%.3g'%b['x'],f2(b['chi2']),sg(b['chi2']-r0[D0])])
tab('mu0^2 profile, CMB+DESI',['mu0^2 eV^2','c2 at bound /1e-3','chi2','- massless','best c2 /1e-3','its x','chi2','- massless'],mu)
KEY=[('LCDM .06 eV','m06',''),('GR massless','massless',''),('massless+c2 best','c2',None),('B x=1e-4','B','x=0.0001'),('B x=1','B','x=1'),('A x=1e-4','A','x=0.0001'),('A best c2','A',None),('.06 eV + c2','m06+c2',None),('massless + A_L','massless+A_L','free'),('massless + A_L (smoothing only)','massless+A_L(smoothing only)','free'),('.06 eV + A_L','m06+A_L','free'),('c2 + A_L','c2+A_L','free'),('B x=1e-4 + A_L','B+A_L','x=0.0001')]
SP={}
for d,n in MAIN:
    rr=[]
    for lab,m,c in KEY:
        r=best(d,m) if c is None else get(d,m,c)
        if r is None or (lab=='A best c2' and r['coord']=='x=0.0001'): continue
        g=get(d,'massless')['split']; SP.setdefault(d,{})[lab]=r['split']; ks=list(g)
        rr.append([lab,6+('c2' in m or lab=='A best c2')+('A_L' in m),e3(r['c2'])]+['%.2f'%r['split'][k] for k in ks]+[f2(r['chi2']),sg(r['chi2']-r0[d])]+['%.4f'%r['params'][k] if k in r['params'] else '-' for k in('tau_reio',)]+['%.3f'%r['params']['ln10^{10}A_s'],'%.2f'%r['derived']['H0'],'%.4f'%r['derived']['Omega_m'],'%.4f'%r['derived']['sigma8'],'/'.join('%.3f'%r['params'][k] for k in('A_L','Alens_smooth') if k in r['params']) or '-'])
    tab('chi2 split, '+n,['model','cosmo. params','c2 /1e-3']+ks+['total','- massless','tau','lnAs','H0','Om','sigma8','A_L'],rr)
from scipy.interpolate import PchipInterpolator
x=np.sqrt([m[0] for m in mu]); y=np.array([float(m[7]) for m in mu]); g=np.linspace(0,x[-1],20001); v=PchipInterpolator(x,y)(g); P['mu0sq']={'min':v.min(),**{'upper dchi2=%g'%D:g[(v-v.min()<D)].max()**2 for D in (1,2.71,4)}}; T.append('\nmu0^2 profile (best stable c2): '+str({k:round(float(q),3) for k,q in P['mu0sq'].items()}))
cv=[]
for lab,m,c in (('LCDM .06 eV','m06',''),('GR massless','massless',''),('massless + free c2','c2','free'),('B x=1e-4','B','x=0.0001')): v=[get(D0,m,q)['chi2'] for q in (c,'start1','start2')]; cv.append([lab]+['%.3f'%x for x in v]+['%.3f'%(max(v)-min(v))])
tab('Convergence: three starting points, CMB+DESI',['model','start 0','start 1','start 2','spread'],cv)
json.dump(dict(fits=O,c2_profiles=P,splits=SP,mu0sq=mu,note='chi2 = -2lnL + calibration priors, smooth low-l EE, real CLASS run at the final point'),open('results.json','w'),indent=1,default=float); open('tables.md','w').write('\n'.join(T)+'\n'); print('\n'.join(T))
