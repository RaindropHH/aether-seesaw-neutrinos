"""Largest natural Lambda over (delta, mu0^2), corrected criteria; c2 from frame stability at each point; c14=2e-7, s_T=1, xi=0."""
from common import *
def fast(v,lim): k=np.argmax(v>lim); return Lg[k] if v[k]>lim else Lg[-1]
def L2(case,c2,d,cc,k13s):
    a,b,k=coef2(case,c2,2e-7); 
    if case=='sym': k=max((k,k13s(np.log(s0(c2,2e-7)))),key=lambda q:abs(q)/(C13P if q>0 else C13M))
    v=XG[:,None]*(TG@np.array([a-b,a,0.])); kt=k+2*d*3/6; pos=v[np.searchsorted(Lg,1e10),1]>0
    return [fast(abs(v[:,0]),cc),fast(abs(v[:,1]),C6 if pos else 3e-20),fast(np.maximum(-v[:,2],0),9e-22),M*np.sqrt(16*np.pi**2*(C13P if kt>0 else C13M)/abs(kt)),float(ksc(c2,2e-7,2e-7))/3]
if __name__=='__main__':
    ls=np.linspace(np.log(1.),np.log(400),40); K=interp1d(ls,[k13K(np.exp(q),1.) for q in ls],kind='cubic')
    dg=np.geomspace(1e-7,1e-1,61); mg=np.r_[0,np.geomspace(1e-4,10,51)]
    TB=[table(d) for d in dg]; CRQ=np.array([[f(m) for f in TB] for m in mg]); cc=np.array([crit(d) for d in dg]); SM=np.array([[Smp(d,m) for d in dg] for m in mg]); G={}
    for cs in('sym','k','eta','full'):
        G[cs]=np.array([[L2(cs,max(CRQ[i,j],2.1e-7),dg[j],cc[j],K) for j in range(len(dg))] for i in range(len(mg))])
    np.savez('grid2.npz',d=dg,m=mg,creq=CRQ,cc=cc,Sm=SM,**{'L_'+k:v for k,v in G.items()})
    J=[int(np.argmin(abs(np.log(dg/x)))) for x in (2e-6,1e-5,1e-4,1e-3,1e-2,.05)]; I=[0]+[int(np.argmin(abs(mg-x))) for x in (1e-2,.1,1,10)]
    print('columns delta',['%.1e'%x for x in dg[J]],' rows mu0^2',['%.1e'%x for x in mg[I]]); show=lambda A:'\n'.join('   '+' '.join('%8.1e'%A[i,j] for j in J) for i in I)
    print('c2'); print(show(CRQ))
    ok=(dg>=1.9e-6)&(dg<=.052); names=['flavour','photon-e','nu-e','c13','ksc/3']
    for cs in G:
        A=G[cs]; print(cs,'natural Lambda'); print(show(A.min(-1))); print(cs,'without flavour'); print(show(A[...,1:].min(-1))); B=A[:,ok]; w,c=np.unique(B.argmin(-1),return_counts=True)
        print('   range %.1e to %.1e ; limiting condition, share of grid:'%(B.min(-1).min(),B.min(-1).max()),{names[i]:'%.2f'%(n/c.sum()) for i,n in zip(w,c)},'; share with Lambda>1e11: %.2f, >1e10: %.2f'%((B.min(-1)>1e11).mean(),(B.min(-1)>1e10).mean()))
