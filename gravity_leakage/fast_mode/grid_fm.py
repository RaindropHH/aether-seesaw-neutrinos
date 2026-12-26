"""Largest natural Lambda over (delta, mu0^2): khronon and general vector with c1=c2.  c14=2e-7, xi=0; c2 from code/rev_tilt.py at each point (2.2% below the companion value at B)."""
from common_fm import *
def fast(v,lim): k=np.argmax(v>lim); return Lg[k] if v[k]>lim else Lg[-1]
z=np.load('../final/grid2.npz'); dg,mg,CRQ,cc=z['d'],z['m'],z['creq'],z['cc']; ok=(dg>=1.9e-6)&(dg<=.052); G={}
ls=np.linspace(np.log(1.02),np.log(400),50); KS={'khr':interp1d(ls,[k13('sphere',np.exp(q)) for q in ls],kind='cubic'),'vec':interp1d(ls,[k13('sphere',np.exp(q),np.exp(q)) for q in ls],kind='cubic')}
J=[int(np.argmin(abs(np.log(dg/x)))) for x in (2e-6,1e-5,1e-4,1e-3,1e-2,.05)]; I=[0]+[int(np.argmin(abs(mg-x))) for x in (1e-2,.1,1,10)]; show=lambda A:'\n'.join('   '+' '.join('%8.1e'%A[i,j] for j in J) for i in I)
for kd in('khr','vec'):
    for cs in('sym','k','eta','full'):
        A=np.zeros(CRQ.shape+(5,))
        for i in range(len(mg)):
            for j in range(len(dg)):
                c2=max(CRQ[i,j],2.2e-7); a,b,_=coef2(cs,c2,2e-7); l=s0(c2,2e-7); t=None if kd=='khr' else l; S=2*dg[j]/2
                ks=[k13('energy',l,t)+S,float(KS[kd](np.log(l)))+S] if cs=='sym' else [k13('k',l,t)+S]
                v=XG[:,None]*(TG@np.array([a-b,a,0.])); pos=v[np.searchsorted(Lg,1e10),1]>0
                A[i,j]=[fast(abs(v[:,0]),cc[j]),fast(abs(v[:,1]),C6 if pos else 3e-20),fast(np.maximum(-v[:,2],0),9e-22),min(lamc13(q) for q in ks),ksc2(c2,2e-7,None if kd=='khr' else c2)/3]
        G[kd+'_'+cs]=A; B=A[:,ok]; w,c=np.unique(B.argmin(-1),return_counts=True); nm=['flavour','photon-e','nu-e','c13','ksc/3']
        print(kd,cs,'range %.1e to %.1e'%(B.min(-1).min(),B.min(-1).max()),{nm[q]:'%.3f'%(n/c.sum()) for q,n in zip(w,c)},'share >1e11 %.2f >1e10 %.2f'%((B.min(-1)>1e11).mean(),(B.min(-1)>1e10).mean()),'; no flavour %.1e to %.1e'%(B[...,1:].min(-1).min(),B[...,1:].min(-1).max()),flush=True); print(show(A.min(-1)),flush=True)
np.savez('grid_fm.npz',d=dg,m=mg,creq=CRQ,Sm=z['Sm'],**G)
