"""posterior summaries under several c2 priors, evidence ratios, upper limits. -> results.json"""
from runs import *
P1=lambda c:c*0+1.
def load(n):
    f=HERE+'/chains/'+n
    return (json.load(open(f+'.json')),np.load(f+'.npz')) if os.path.exists(f+'.json') else (None,None)
def wq(x,w,q): i=np.argsort(x); c=np.cumsum(w[i]); return np.interp(q,(c-.5*w[i])/c[-1],x[i])
def summ(x,w):
    q=wq(x,w,[.025,.16,.5,.84,.975,.05,.95]); m=(w*x).sum()/w.sum(); s=np.sqrt((w*(x-m)**2).sum()/w.sum()); return dict(mean=float(m),sd=float(s),med=float(q[2]),lo68=float(q[1]),hi68=float(q[3]),lo95=float(q[0]),hi95=float(q[4]),low95one=float(q[5]),up95one=float(q[6]))
def lnLc(c2,lo,lnZfree):
    """ln Z(c2) (absolute, common units): marginal likelihood of c2 as a smooth curve: polynomial of ln density, Poisson fit to a fine histogram (no boundary bias)"""
    e=np.linspace(lo,min(C2MAX,np.quantile(c2,.9995)*1.05),61); h,_=np.histogram(c2,e); x=(e[1:]+e[:-1])/2; u=(x-lo)/(e[-1]-lo); A=np.stack([u**k for k in range(6)],1); g=np.linalg.lstsq(A[h>50],np.log(h[h>50]),rcond=None)[0]
    for _ in range(30): mu=np.exp(np.clip(A@g,-30,30)); g=g+np.linalg.solve((A*mu[:,None]).T@A+1e-6*np.eye(6),A.T@(h-mu))
    nrm=np.log(len(c2)*(e[1]-e[0])); hi=e[-1]
    return (lambda c: np.where(c<=hi,np.stack([(np.minimum(c,hi)-lo)**k/(hi-lo)**k for k in range(6)],-1)@g-nrm+lnZfree, -1e6-np.asarray(c)*0)),hi
def quant(lnp,xg,qs):   # density per unit x on grid xg
    p=np.exp(lnp-lnp.max()); c=np.concatenate([[0],np.cumsum((p[1:]+p[:-1])/2*np.diff(xg))]); return np.interp(qs,c/c[-1],xg)
def logprior(L,lo,a,b=.1):
    """flat log10 c2 on [a,b]: quantiles of log10 c2 and ln evidence"""
    x=np.linspace(np.log10(max(a,lo)),np.log10(b),40001); l=L(np.maximum(10**x,lo)); m=l.max(); Z=m+np.log(np.trapezoid(np.exp(l-m),x)/(np.log10(b)-np.log10(a))); q=quant(l,x,[.025,.05,.16,.5,.84,.95,.975]); p=np.exp(l-m); p/=np.trapezoid(p,x); mu=np.trapezoid(p*x,x)
    return dict(q=list(map(float,q)),up95=float(10**q[5]),mean=float(mu),sd=float(np.sqrt(np.trapezoid(p*(x-mu)**2,x))),lnZ=float(Z))
def plog(L,t):
    x=np.linspace(-13,.1,60001); l=L(10**x); p=np.exp(l-l.max()); return p[x>np.log10(t)].sum()/p.sum()
def one(d,m,late=0):
    s=['','__late','__pub'][late]; J1,c=load('%s__%s__c2free%s'%(d,m,s)); J0,z0=load('%s__%s__c2=0'%(d,m)); 
    if J1 is None: return None
    lo=0. 
    if m=='B': lo=float(np.quantile(c['c2'],1e-5))
    X,D=c['X'],c['der']; o=dict(Rm1=J1['Rm1'],neff=J1['neff'],lnZfree=J1['lnZ_unnorm'],lnZ_err=J1['lnZ_err']); L,hi=lnLc(c['c2'],lo,J1['lnZ_unnorm']); o['Lratio_at_c2max']=float(np.exp(L(np.array([hi]))[0]-L(np.linspace(lo,hi,500)).max()))
    q={'c2':X[:,6],'H0':D[:,0],'Om':D[:,1],'sigma8':D[:,3],'S8':D[:,3]*np.sqrt(D[:,1]/.3),'tau':X[:,5],'ns':X[:,4],'omega_b':X[:,1],'omega_cdm':X[:,2],'lnA':X[:,3],'rdrag':D[:,2]}
    if m=='mnu': q['mnu']=X[:,7]
    if m=='B': q['x']=X[:,6]/crit(X[:,1],X[:,2])-1
    w=np.ones(len(X)); o['flat']={k:summ(v,w) for k,v in q.items()}
    g=np.linspace(lo,hi,4000); lg=L(g); o['P_above_6.3e-4_log']=float(plog(L,6.3e-4)) if m!='B' else None; o['c2_peak']=float(g[lg.argmax()]); o['lnLmax_over_L0']=float(lg.max()-lg[0])
    o['curve']=dict(c2=list(map(float,np.linspace(lo,hi,200))),lnL=list(map(float,L(np.linspace(lo,hi,200))-lg.max())))
    if m!='B':
        o['log']={'%g'%a:logprior(L,0.,a) for a in (1e-13,1e-6,1e-5,1e-4)}
        if J0 is not None:
            o['lnZ0']=J0['lnZ_unnorm']; o['lnZ0_from_curve']=float(lg[0]); q0={'H0':z0['der'][:,0],'Om':z0['der'][:,1],'sigma8':z0['der'][:,3],'S8':z0['der'][:,3]*np.sqrt(z0['der'][:,1]/.3),'tau':z0['X'][:,5],'ns':z0['X'][:,4],'omega_b':z0['X'][:,1],'omega_cdm':z0['X'][:,2],'lnA':z0['X'][:,3],'rdrag':z0['der'][:,2]}
            if m=='mnu': q0['mnu']=z0['X'][:,7]
            w0=np.ones(len(z0['X'])); o['c2=0']={k:summ(v,w0) for k,v in q0.items()}
            # log prior on [1e-5,.1]: below 1e-4 use the c2=0 chain
            x=np.linspace(-4,-1,20001); hiZ=np.trapezoid(np.exp(L(10**x)-lg.max()),x); loZ=np.exp(J0['lnZ_unnorm']-lg.max())*1.; k=X[:,6]>1e-4; w=1/X[k,6]; w*=hiZ/w.sum()
            o['log_1e-5_all']={a:summ(np.r_[q0[a],q[a][k]],np.r_[w0/len(w0)*loZ,w]) for a in q0}
    else:
        x=np.linspace(np.log10(lo),-1,20001); w=1/X[:,6]; o['log']={k:summ(v,w) for k,v in q.items()}
    o['chi2min_sampled']=J1['chi2min_sampled']
    # integrated likelihoods over c2 (not yet divided by the prior range): flat measure dc2 and dlnc2
    o['I_flat']=J1['lnZ_unnorm']; xx=np.linspace(np.log(max(lo,1e-7)),np.log(.1),60001); l=L(np.exp(xx)); mm=l.max(); o['I_log_above_1e-7']=float(mm+np.log(np.trapezoid(np.exp(l-mm),xx)))
    return o
if __name__=='__main__':
    R_={}
    for d in DATA:
        for m in ('massless','m06','mnu','B'):
            for lt in (0,1,2):
                r=one(d,m,lt)
                if r: R_['%s|%s%s'%(d,m,['','|late','|pub'][lt])]=r
    BF={}
    for d in DATA:
        g=lambda m:R_.get('%s|%s'%(d,m)); M=g('massless')
        if not M or 'lnZ0' not in M: continue
        b={}; z0=M['lnZ0']; Jc,_=load('%s__B__c2crit'%d); B=g('B')
        for m in ('m06','mnu'):
            if g(m) and 'lnZ0' in g(m): b[m+' (c2=0)']=g(m)['lnZ0']-z0-(np.log(MMAX) if m=='mnu' else 0)
        for cm in (.005,.013,.04,.0833):
            for m in ('massless','m06','mnu'):
                if g(m): c=np.linspace(0,min(cm,C2MAX),4000); k=np.array(g(m)['curve']['lnL']); y=np.interp(c,g(m)['curve']['c2'],k,right=-60); b['%s+c2 flat[0,%g]'%(m,cm)]=g(m)['lnZfree']+np.log(np.trapezoid(np.exp(y),c)/np.trapezoid(np.exp(k),g(m)['curve']['c2']))-np.log(cm)-(np.log(MMAX) if m=='mnu' else 0)-z0
            if B:
                c=np.linspace(B['curve']['c2'][0],min(cm,C2MAX),4000); k=np.array(B['curve']['lnL']); y=np.interp(c,B['curve']['c2'],k,right=-60); I=B['lnZfree']+np.log(np.trapezoid(np.exp(y),c)/np.trapezoid(np.exp(k),B['curve']['c2']))-z0; b['B flat[crit,%g]'%cm]=I-np.log(cm-c[0]); b['B flat[0,%g], c2<crit excluded'%cm]=I-np.log(cm)
        for a in (1e-13,1e-6,1e-4):
            for cm in (.013,.1):
                for m in ('massless','m06','mnu'):
                    if g(m) and 'lnZ0' in g(m): I=g(m)['I_log_above_1e-7']-z0-(np.log(MMAX) if m=='mnu' else 0); L0=g(m)['lnZ0']-z0-(np.log(MMAX) if m=='mnu' else 0); n=np.log(cm/a); v=np.exp(I)+(np.exp(L0)*np.log(1e-7/a) if a<1e-7 else -np.exp(L0)*np.log(a/1e-7)); b['%s+c2 log[%g,%g]'%(m,a,cm)]=float(np.log(v/n))
                if B: I=B['I_log_above_1e-7']-z0; b['B log[%g,%g], c2<crit excluded'%(a,cm)]=I-np.log(np.log(cm/a)); b['B log[crit,%g]'%cm]=I-np.log(np.log(cm/B['curve']['c2'][0]))
        if Jc: b['B with c2 pinned to crit (no free parameter)']=Jc['lnZ_unnorm']-z0
        BF[d]={k:round(float(v),3) for k,v in b.items()}
    json.dump(dict(posteriors=R_,lnB_vs_massless_c2_0=BF),open(HERE+'/results.json','w'),indent=1)
    for k,v in R_.items():
        c=v['flat']['c2']; print('%-44s R-1 %.3f c2 %.2e +- %.2e [68: %.2e %.2e] [95: %.2e %.2e] up95 %.2e peak %.2e lnLmax/L0 %.2f edge %.0e'%(k,v['Rm1'],c['mean'],c['sd'],c['lo68'],c['hi68'],c['lo95'],c['hi95'],c['up95one'],v['c2_peak'],v['lnLmax_over_L0'],v['Lratio_at_c2max']),'| log[1e-13]: up95 %.2e mean %.2f+-%.2f'%(v['log']['1e-13']['up95'],v['log']['1e-13']['mean'],v['log']['1e-13']['sd']) if '1e-13' in v['log'] else '', '| Z0 check %.2f'%(v['lnZ0_from_curve']-v['lnZ0']) if 'lnZ0' in v else '')
    for d,b in BF.items(): print(d); [print('   %-50s %+.2f'%x) for x in b.items()]
