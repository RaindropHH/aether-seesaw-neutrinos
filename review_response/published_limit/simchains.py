"""Distribution of the published statistics if the chains hold N_eff independent samples of a computed posterior; all limits from GetDist as in the paper.
usage: simchains.py <N_eff> <nrep> <posterior names...>   -> sim/<name>_N<N>.json"""
import sys,json,os,logging; logging.disable(logging.WARNING); import numpy as np, getdist; getdist.chains.print_load_details=False
from getdist import MCSamples
import pubfit as pf; HERE=pf.HERE; g=np.linspace(-13,.1,600)
def load(n):
    z=np.load(HERE+'/post/%s.npz'%n); Y=z['Y'].reshape(-1,z['Y'].shape[-1]).astype(float); m,w,d,mode=n.split('_')[:4]; E=EM.setdefault((m,w),None) or pf.PEmu(m,w); EM[(m,w)]=E; P=pf.PPost(E,d,des=__import__('desemu').DesFull() if n.endswith('desfull') else 'gauss'); v,o,X,D,om,c2,eta,F=P.m2l(Y,parts=True)
    a2=eta*(eta*(1+2*c2)-c2)/(c2*(2-eta)); q=dict(H0=D[:,0],Om=om,s8=D[:,2],lc2=Y[:,7],leta=Y[:,8],G=1-F,al1=-4*eta,al2=a2,chi2=v)
    if m=='mnu': q['mnu']=X[:,8]
    return q
EM={}
def stats(q,idx):
    n=['lc2','leta','G','al1','al2']+(['mnu'] if 'mnu' in q else []); S=MCSamples(samples=np.array([q[k][idx] for k in n]).T,names=n,ranges={'lc2':(-13,.1),'leta':(-13,.1),'G':(0,None),'al1':(None,0),**({'mnu':(0,None)} if 'mnu' in q else {})},settings={'ignore_rows':0})
    M=S.getMargeStats(); r={}
    for k in n: l=M.parWithName(k).limits[1]; r[k+'_95']=float(l.lower if k=='al1' else l.upper)
    r['lc2_q95']=float(np.quantile(q['lc2'][idx],.95)); r['leta_q95']=float(np.quantile(q['leta'][idx],.95)); r['G_q95']=float(np.quantile(q['G'][idx],.95)); r['al2_q95']=float(np.quantile(q['al2'][idx],.95))
    for k in ('H0','Om','s8','lc2','leta'): r[k+'_mean']=float(q[k][idx].mean()); r[k+'_sd']=float(q[k][idx].std())
    r['chi2mean']=float(q['chi2'][idx].mean()); p=S.get1DDensity('lc2').Prob(g); c=np.cumsum(p); c/=c[-1]; k=(g>-12.3)&(g<-6); r.update(curve_q95=float(np.interp(.95,c,g)),curve_rough=float(p[k].max()/max(p[k].min(),1e-9)),curve_peak=float(g[p.argmax()]))
    return r
if __name__=='__main__':
    N,nr=int(sys.argv[1]),int(sys.argv[2]); os.makedirs(HERE+'/sim',exist_ok=True); rng=np.random.default_rng(N)
    for n in sys.argv[3:]:
        q=load(n); L=len(q['lc2']); R=[stats(q,rng.integers(L,size=N)) for _ in range(nr)]; json.dump({k:[r[k] for r in R] for k in R[0]},open(HERE+'/sim/%s_N%d.json'%(n,N),'w'))
        print(n,'N_eff',N,{k:'%.3g [%.3g,%.3g]'%tuple(np.quantile([r[k] for r in R],[.5,.025,.975])) for k in ('lc2_95','lc2_q95','leta_95','G_95','al1_95','al2_95','al2_q95','lc2_mean','curve_q95','curve_rough')},flush=True)
