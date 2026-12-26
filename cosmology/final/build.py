"""builds final_numbers.json and tables.txt from fit files. Every entry carries its file(s) of origin."""
from finlib import *; from finlib import _q
from scipy.interpolate import CubicSpline,PchipInterpolator
from scipy.stats import norm
REL=lambda f:f.replace(R+'/','')
OUT={}; T=[]; pr=lambda *a:(print(*a),T.append(' '.join(map(str,a))))
def chi(n):
    r=get(n); return None if r is None else r['chi2_total_smooth_lowE']
def best(d,m):
    """lowest chi2 over start variants and, for c2 models, over the c2 grid of fit_profiles"""
    c=[]
    for n in (d+'|'+m,d+'|'+m+' start2'):
        r=get(n)
        if r: c.append((r['chi2_total_smooth_lowE'],float(aefit.convert({**r['fixed'],**r['params']}).get('ae_c2',0)),REL(r['file'])))
    if m in ('c2','m06+c2','A free') and d in _q:
        k={'c2':'c2','m06+c2':'m06+c2','A free':'A'}[m]
        for f in glob.glob(R+'/fit_profiles/results/%s__hm15__%s__*.json'%(_q[d],k)):
            r=json.load(open(f)); c.append((r['chi2_total_smooth_lowE'],r['c2'],REL(f)))
    return min(c) if c else None
MODS=['m06','massless','m06+c2','c2','B','A bound','A free','massless+A_L','m06+A_L']
FD={}
for d in D:
    e={}
    for m in MODS:
        b=best(d,m)
        if b: e[m]={'chi2':round(b[0],3),'c2':b[1],'file':b[2]}
    if e: FD[d]=e
OUT['fits']=FD
pr('data | .06 | massless | .06+c2 (c2) | massless+c2 (c2) | B || .06-m0 | c2-m0 | B-m0 | B-c2 | B-.06 | B-(.06+c2) | (.06+c2)-c2 | sigma(c2,m0) | sigma(c2,.06)')
DF={}
for d,e in FD.items():
    if not all(k in e for k in ('massless','B','c2')): continue
    x={k:v['chi2'] for k,v in e.items()}; g=lambda a,b:round(x[a]-x[b],2) if a in x and b in x else None
    q={'m06-massless':g('m06','massless'),'c2-massless':g('c2','massless'),'B-massless':g('B','massless'),'B-c2':g('B','c2'),'B-m06':g('B','m06'),'B-(m06+c2)':g('B','m06+c2'),'(m06+c2)-c2':g('m06+c2','c2'),'(m06+c2)-m06':g('m06+c2','m06'),
       'A_free-c2':g('A free','c2'),'A_bound-massless':g('A bound','massless'),'A_free-massless':g('A free','massless'),'massless+A_L-massless':g('massless+A_L','massless'),'m06+A_L-m06':g('m06+A_L','m06')}
    q['sigma_c2_massless']=round(max(0,-q['c2-massless'])**.5,2); q['sigma_c2_m06']=round((-q['(m06+c2)-m06'])**.5,2) if q['(m06+c2)-m06'] is not None else None
    q={k:v for k,v in q.items() if v is not None}; DF[d]=q
    f=lambda k:'%.2f'%x[k] if k in x else '-'; c=lambda k:'(%.2f)'%(e[k]['c2']*1e3) if k in e else ''
    pr(d,'|',f('m06'),'|',f('massless'),'|',f('m06+c2'),c('m06+c2'),'|',f('c2'),c('c2'),'|',f('B'),'||',*[str(q.get(k,'-'))+' |' for k in ('m06-massless','c2-massless','B-massless','B-c2','B-m06','B-(m06+c2)','(m06+c2)-c2','sigma_c2_massless','sigma_c2_m06')])
OUT['differences']=DF
pr('\nA'); [pr(d,{k:v for k,v in q.items() if 'A' in k}) for d,q in DF.items() if any('A' in k for k in q)]
RG={}
for nm,sel in (('CMB+DESI, 16 likelihood choices',[d for d in DF if re.match(r'(cam|plik)-(ee18|sr2)-(nolens|pr3|pr4|act)\+desi$',d)]),('Planck+ACT CMB+DESI, choices run',[d for d in DF if d.startswith('pact') and d.endswith('+desi')])):
    RG[nm]={k:[min(v),max(v)] for k in ('m06-massless','c2-massless','B-massless','B-c2','B-m06','B-(m06+c2)','(m06+c2)-c2','sigma_c2_massless','sigma_c2_m06') if (v:=[DF[d][k] for d in sel if k in DF[d]])}; RG[nm]['n']=len(sel); RG[nm]['data']=sel; RG[nm]['B-massless>0 in']=[d for d in sel if DF[d]['B-massless']>0]; pr('\nrange',nm,RG[nm])
OUT['ranges']=RG
# c2 profiles
def c2prof(d,k='c2',base='massless'):
    p={}
    for f in glob.glob(R+'/fit_profiles/results/%s__hm15__%s__*.json'%(_q[d],k)):
        if 'start' in f: continue
        r=json.load(open(f)); p[round(r['c2'],7)]=r['chi2_total_smooth_lowE']
    r=get(d+'|'+k); 
    if r and '/final/' in r['file']: p[round(r['params']['ae_c2'],7)]=r['chi2_total_smooth_lowE']
    p[0.]=chi(d+'|'+base); x=np.array(sorted(p)); keep=[0]
    for i in range(1,len(x)):
        if x[i]-x[keep[-1]]>8e-5: keep.append(i)
        elif p[x[i]]<p[x[keep[-1]]] and keep[-1]: keep[-1]=i
    x=x[keep]; y=np.array([p[a] for a in x]); g=np.linspace(0,x[-1],20001); v=CubicSpline(x,y)(g); i=v.argmin(); o={'c2_min':float(g[i]),'chi2_min':float(v[i]),'at_c2=0_minus_min':float(y[0]-v[i]),'at_published_6.3e-4':float(np.interp(6.3e-4,g,v)-v[i]),'at_published_1.6e-3':float(np.interp(1.6e-3,g,v)-v[i]),'n':len(x)}
    for t in (1,2.71,4): z=g[v-v[i]<=t]; o['dchi2=%g'%t]=[float(z[0]) if z[0]>0 else None,float(z[-1]) if z[-1]<g[-1] else None]
    return o
OUT['c2_profile']={}
for d in (C,'cam-ee18-act',P,'cam-ee18-act+desi+dovekie','cam-ee18-act+desi+pantheon'): OUT['c2_profile'][d]={**c2prof(d),'file':'fit_profiles/results/'+_q[d]+'__hm15__c2__*.json'}; pr('c2 prof',d,OUT['c2_profile'][d])
OUT['c2_profile'][C+' .06 eV']={**c2prof(C,'m06+c2','m06'),'file':'fit_profiles/results/CMB+desi__hm15__m06+c2__*.json'}; pr('c2 prof .06',OUT['c2_profile'][C+' .06 eV'])
# m' profile
def mprof(d,delta=.01,vec=False,extra_min=None):
    pts={}
    def put(mb,ch,f,c2):
        mb=round(mb,6)
        if mb not in pts or ch<pts[mb][0]: pts[mb]=(ch,f,c2)
    mus=(0,.003,.01,.03,.05,.07,.1,.15,.2,.4)
    for n in list(EXT)+[a.split('.json')[0] for a in []]+J+J2+[d+'|B',d+'|B start2']:
        dd,m=n.split('|')
        if dd!=d or ('vec' in m and not vec): continue
        r=get(n)
        if r is None: continue
        fx=r['fixed']
        if 'ae_mu0sq' not in fx or 'A_L' in r['params'] or fx.get('ae_delta',.01)!=delta: continue
        x=fx.get('ae_x',r['params'].get('ae_x')); mb=float(aefit.mprime(fx['ae_mu0sq'],delta).mean())
        if x is None: continue
        c2=float(aefit.convert({**fx,**r['params']})['ae_c2'])
        if vec and c2<VB(fx['ae_mu0sq'])*(1-2e-3): continue
        put(mb,r['chi2_total_smooth_lowE'],REL(r['file']),c2)
    if d in _q and delta==.01:
        for f in glob.glob(R+'/fit_profiles/results/%s__hm15__*.json'%_q[d]):
            r=json.load(open(f)); fx=r['fixed']
            if 'ae_mu0sq' not in fx or 'A_L' in r['params']: continue
            if vec and r['c2']<VB(fx['ae_mu0sq'])*(1-2e-3): continue
            put(float(aefit.mprime(fx['ae_mu0sq']).mean()),r['chi2_total_smooth_lowE'],REL(f),r['c2'])
    if delta!=.01: put(0.,chi_c2(d),best(d,'c2')[2],best(d,'c2')[1])
    m=np.array(sorted(pts)); y=np.array([pts[a][0] for a in m]); mn=min(y.min(),extra_min or 1e9); g=np.linspace(m[0],m[-1],20001); v=PchipInterpolator(m,y)(g); v2=CubicSpline(m,y)(g); o={'min':float(mn),'points':[{'mbar_eV':float(a),'mu0sq':float(mu_of(a,delta)) if a>=aefit.mprime(0,delta).mean()-1e-7 else None,'chi2-min':round(float(pts[a][0]-mn),2),'chi2':round(pts[a][0],3),'c2':pts[a][2],'file':pts[a][1]} for a in m]}
    for t in (1,2.71,4):
        L=[]
        for vv in (v,v2):
            z=np.where((vv-mn>t)&(g>g[vv.argmin()]))[0]; L.append(float(g[z[0]]) if len(z) else None)
        o['upper mbar dchi2=%g'%t]=L; o['upper mu0sq dchi2=%g'%t]=[None if a is None else round(float(mu_of(a,delta)),4) for a in L]
    return o
def chi_c2(d): return best(d,'c2')[0]
_vx=PchipInterpolator([0,.003,.01,.03,.05,.08,.1,.15,.2,.4],[3.5838e-4,7.3181e-4,1.1695e-3,1.935e-3,2.4765e-3,3.1201e-3,3.4853e-3,4.2672e-3,4.9305e-3,7.0016e-3]); VB=lambda mu:float(_vx(mu))
OUT['mprime_profile']={}
for lab,d,de,vec in (('CMB+DESI',C,.01,0),('P-ACT-L+DESI',P,.01,0),('CMB+DESI, SRoll2 EE + PR4 lensing',SP,.01,0),('CMB+DESI delta=.001',C,.001,0),('CMB+DESI delta=.03',C,.03,0),('CMB+DESI delta=.059',C,.059,0),('CMB+DESI, vector bound (c1->0)',C,.01,1),('P-ACT-L+DESI, vector bound (c1->0)',P,.01,1)):
    try: o=mprof(d,de,vec,None if de==.01 else OUT['mprime_profile']['CMB+DESI']['min'])
    except Exception as e: pr('!!',lab,repr(e)); continue
    OUT['mprime_profile'][lab]=o; pr('\nmprime',lab,'min %.2f'%o['min'],{k:v for k,v in o.items() if k[:3]=='upp'}); [pr('   %.2f meV mu0sq %s  +%.2f  c2 %.3e'%(p['mbar_eV']*1e3,'%.4f'%p['mu0sq'] if p['mu0sq'] is not None else '-',p['chi2-min'],p['c2'])) for p in o['points']]
# tension CMB / DESI
DA=10.271; cm='cam-ee18-act'; TT={}
for m in ('m06','massless','m06+c2','c2','B','A bound','A free','massless+A_L','m06+A_L'):
    if m in FD[C] and m in FD.get(cm,{}): TT[m]={'chi2(CMB+DESI)-chi2(CMB)-chi2(DESI)':round(FD[C][m]['chi2']-FD[cm][m]['chi2']-DA,2)}
OUT['tension']={**TT,'DESI_alone_chi2min':DA,'file':'final/desionly.py + fits of '+C+' and '+cm}; pr('\ntension',TT)
if 'pact-sr2-act' in FD:
    TP={m:round(FD[P][m]['chi2']-FD['pact-sr2-act'][m]['chi2']-DA,2) for m in FD['pact-sr2-act'] if m in FD[P]}; OUT['tension_PACTL']=TP; pr('tension P-ACT-L',TP)
json.dump(OUT,open(HERE+'/fitpart.json','w'),indent=1,default=float); open(HERE+'/tables.txt','w').write('\n'.join(T))
