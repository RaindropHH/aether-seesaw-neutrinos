"""ACT DR6 lite chi2: (1) our likelihood object at ACT's own released minimum (CLASS), (2) which bins could give -9.8 at both best fits."""
import sys; sys.path.insert(0,__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/cosmology/setup')
from fitlib import *
def main():
    pl=pool(4,1)
    r1=json.load(open(F+'/setup/baseline_actonly.json')); r2=json.load(open(F+'/setup/baseline_cmb.json'))
    P={'ours ACT':(r1['actlite+lowEEsroll2:m06'],['lowEEsroll2','actlite']),'ours P-ACT':(r2['P-ACT:m06'],['lowTT','lowEEsroll2','planckcut','actlite'])}
    A={'ACT released min':dict(omega_b=2.259958397e-02,omega_cdm=1.238182387e-01,**{'100*theta_s':1.040772418,'ln10^{10}A_s':3.052587555},n_s=9.651935007e-01,tau_reio=5.525514346e-02,A_act=1.000207160,P_act=9.998707449e-01,A_planck=1.000207160),
       'P-ACT released min':dict(omega_b=2.249754018e-02,omega_cdm=1.191918509e-01,**{'100*theta_s':1.040965128,'ln10^{10}A_s':3.055451340},n_s=9.711681806e-01,tau_reio=6.013004225e-02,A_act=1.000970418,P_act=1.002238754,A_planck=1.000970418)}
    # their theta* is at the CAMB z_star; use H0 instead to fix the distance
    H={'ACT released min':66.11072915,'P-ACT released min':67.67354479}
    jobs=[];tag=[]
    for k,(r,_) in P.items(): jobs.append(({**BASE,**NU['m06'],**PREC['fit'],**r['params'],'l_max_scalars':9100},F+'/class_ref'));tag.append((k,r['nuis'],r['chi2']))
    for k,a in A.items():
        p={q:v for q,v in a.items() if q not in('A_act','P_act','A_planck','100*theta_s')}; p['H0']=H[k]
        jobs.append(({**BASE,**NU['m06'],**PREC['fit'],**p,'l_max_scalars':9100},F+'/class_ref')); tag.append((k,{q:a[q] for q in('A_act','P_act','A_planck')},None))
    T=pl.starmap(theory,jobs,chunksize=1); L=Likes(['lowTT','lowEEsroll2','planckcut','actlite']); o=L.o['actlite']; D={}
    for (k,q,c),t in zip(tag,T):
        L.set_theories([t]); x=L.chi2s({**q},t,exact=True); print(k,{a:round(b,3) for a,b in x.items()},'100theta_s %.5f'%t['der'][4],'stored',c,flush=True)
        v=np.zeros(135)
        for m in o.spec_meta:
            d=t[m['pol']][m['window'].values]/q['A_act']**2; d=d/q['P_act']**(m['pol'].count('e')); v[m['idx']]=m['window'].weight.T@d
        D[k]=o.data_vec-v
    C=o.covmat; I=np.linalg.inv(C)
    cut={'all':np.ones(135,bool)}; ell=np.concatenate([m['ell'] for m in o.spec_meta]); 
    for a in (0,1,2): cut['only '+('TT','TE','EE')[a]]=np.arange(135)//45==a
    for lm in (4000,5000,6000): cut['l<%d'%lm]=ell<lm
    for lm in (650,700,800): cut['l>%d'%lm]=ell>lm
    for k,mk in cut.items(): print('%-10s n=%d'%(k,mk.sum()),{a:round(float(d[mk]@np.linalg.inv(C[np.ix_(mk,mk)])@d[mk]),2) for a,d in D.items()})
    a,b=D['ours ACT'],D['ours P-ACT']; print('diagonal only',(a**2/np.diag(C)).sum(),(b**2/np.diag(C)).sum())
    print('ratios',142.2/(a@I@a),147.7/(b@I@b),' Hartlap factor (n-137)/(n-1)=.936..938 -> n =',[ (137-h)/(1-h) for h in (.9356,.9377)])
    S=[]
    for i in range(135):
        m=np.arange(135)!=i; J=np.linalg.inv(C[np.ix_(m,m)]); S.append((a@I@a-a[m]@J@a[m],b@I@b-b[m]@J@b[m],('TT','TE','EE')[i//45],ell[i]))
    print('largest single-bin contributions (ACT, P-ACT, spec, l)',sorted(S,key=lambda s:-s[0])[:6])
if __name__=='__main__': main()
