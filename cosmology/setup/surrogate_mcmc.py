"""Demo: Taylor surrogate at the best fit -> MCMC in minutes on 1 process; then check surrogate chi2 against direct CLASS at posterior samples.
usage: surrogate_mcmc.py <key in baseline_cmb.json> <nsteps> <nproc> <threads>"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/setup')
from fitlib import *
if __name__=='__main__':
    key,N,np_,th=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); r=json.load(open(F+'/setup/baseline_cmb.json'))[key]
    c=key.split(':')[0].split('+'); L=Likes(COMBO.get(c[0],[c[0]])+c[1:]); n=list(P0); x=np.array([r['params'][k] for k in n]); hh=np.array([H0[k] for k in n]); pl=pool(np_,th)
    mk=lambda v:{**r['fixed'],**{k:float(a) for k,a in zip(n,v)}}; t0=time.time(); I=np.eye(6)
    T=pl.starmap(theory,[(mk(v),) for v in [x]+[x+s*hh*e for s in(1,-1) for e in I]],chunksize=1); S=Surrogate(n,x,hh,T[0],T[1:7],T[7:]); L.set_theories(S.B); print('stencil s',time.time()-t0)
    q0=np.array([r['nuis'][k] for k in L.nuis]); sq=np.array([NUIS[k][1] for k in L.nuis]); lo=np.array([NUIS[k][2] for k in L.nuis]); hi=np.array([NUIS[k][3] for k in L.nuis])
    def m2l(y):
        q=q0+sq*y[6:]
        if (q<lo).any() or (q>hi).any() or x[5]+hh[5]*y[5]<.01: return np.inf,None
        t,w=S(x+hh*y[:6]); qq=dict(zip(L.nuis,q)); v=sum(L.chi2s(qq,t,w=w).values())+L.prior(qq); return (v if np.isfinite(v) else np.inf),t['der']
    d=len(q0)+6; rng=np.random.default_rng(0); y=np.zeros(d); e=.05
    Hs=np.zeros((d,d)); f=lambda v:m2l(v)[0]; E=np.eye(d)*.2; f0=f(y)
    for i in range(d):
        for j in range(i+1): Hs[i,j]=Hs[j,i]=(f(E[i]+E[j])-f(E[i]-E[j])-f(E[j]-E[i])+f(-E[i]-E[j]))/(4*.04)
    ev,U=np.linalg.eigh(Hs/2); C=U@np.diag(1/np.maximum(ev,.05))@U.T; A=np.linalg.cholesky(C)*2.38/np.sqrt(d)
    ch=[];cd=[];cv=[];v,der=m2l(y);ac=0;t0=time.time()
    for i in range(N):
        z=y+A@rng.normal(size=d); vz,dz=m2l(z)
        if vz<v or rng.random()<np.exp((v-vz)/2): y,v,der=z,vz,dz; ac+=1
        ch.append(y);cd.append(der);cv.append(v)
        if i in(2000,8000) : B=np.cov(np.array(ch)[i//2:].T)+1e-6*np.eye(d); A=np.linalg.cholesky(B)*2.38/np.sqrt(d)
    ch,cd,cv=map(np.array,(ch,cd,cv)); b=N//5; print('steps',N,'accept',ac/N,'s',time.time()-t0)
    a1,a2=cd[b:(N+b)//2],cd[(N+b)//2:]; print('half-chain shift/sigma',np.round((a1.mean(0)-a2.mean(0))/cd[b:].std(0),2))
    X=x+hh*ch[:,:6]
    for k,j in zip(n,range(6)): print(f'  {k:14s} {X[b:,j].mean():.5f} +- {X[b:,j].std():.5f}')
    for k,j in zip(DER[:4],range(4)): print(f'  {k:14s} {cd[b:,j].mean():.4f} +- {cd[b:,j].std():.4f}')
    np.savez(F+'/setup/mcmc_'+key.replace(':','_').replace('+','_')+'.npz',X=X[b::10],q=(q0+sq*ch[:,6:])[b::10],der=cd[b::10],m2logpost=cv[b::10],names=n,nuis=L.nuis)
    idx=np.linspace(b,N-1,16).astype(int); Td=pl.starmap(theory,[(mk(X[i]),) for i in idx],chunksize=1); D=[]
    for i,t in zip(idx,Td): L.set_theories([t]); qq=dict(zip(L.nuis,q0+sq*ch[i,6:])); D.append(sum(L.chi2s(qq,t).values())+L.prior(qq)-cv[i])
    print('direct minus surrogate chi2 at 16 posterior samples: mean %.3f rms %.3f max %.3f'%(np.mean(D),np.std(D),np.abs(D).max()),' (typical chi2-min there %.1f)'%np.mean(cv[idx]-cv.min()))
