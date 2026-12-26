"""direct CLASS runs at random posterior samples; importance weights exp(-(chi2_direct-chi2_emulated)/2). usage: reweight.py <nproc> <threads> <nsamp> <job name>..."""
from runs import *
from design import job as cjob
if __name__=='__main__':
    np_,th,ns=map(int,sys.argv[1:4]); pl=pool(np_,th); os.makedirs(HERE+'/rw',exist_ok=True)
    for n in sys.argv[4:]:
        o=HERE+'/rw/'+n+'.json'
        if os.path.exists(o): continue
        d,m,c=n.split('__')[:3]; z=np.load(HERE+'/chains/'+n+'.npz'); i=np.random.default_rng(3).choice(len(z['X']),ns,replace=False); X=z['X'][i]; q=z['q'][i].astype(float); nu=json.load(open(HERE+'/chains/'+n+'.json'))['nuis']
        dd=HERE+'/rw/'+n; os.makedirs(dd,exist_ok=True); t0=time.time(); pl.map(cjob,[(m,k,X[k],dd+'/%03d.npz'%k) for k in range(ns)],chunksize=1)
        L=Likes(DATA[d][0]); D=[];xx=[]
        F_=Fast(DATA[d][0],Emu(m),extra=DATA[d][1])
        for k in range(ns):
            f=dd+'/%03d.npz'%k
            if not os.path.exists(f): continue
            t=dict(np.load(f)); t.pop('x'); Q=dict(zip(nu,q[k])); 
            if L.fc or L.fl: L.set_theories([t])
            a=L.chi2s(Q,t); b=F_.parts(X[k:k+1],{u:np.array([v]) for u,v in Q.items()}); D.append([a[u]-b[u][0] for u in L.keys]); xx.append(X[k])
        D=np.array(D); xx=np.array(xx); s=D.sum(1); w=np.exp(-(s-s.mean())/2); w/=w.sum(); par=['c2','lnA','tau','mnu']; col=[6,3,5]+([7] if xx.shape[1]==8 else [])
        sh={p:float((w@xx[:,c]-xx[:,c].mean())/max(xx[:,c].std(),1e-30)) for p,c in zip(par,col)}; cor=float(np.corrcoef(s,xx[:,6])[0,1]) if xx[:,6].std()>0 else 0.
        r=dict(n=len(s),mean=float(s.mean()),rms=float(s.std()),max=float(abs(s-s.mean()).max()),ess=float(1/(w**2).sum()),shift_sigma=sh,corr_c2=cor,rms_parts=dict(zip(L.keys,map(float,D.std(0))))); json.dump(r,open(o,'w'),indent=1); print(n,json.dumps({k:v for k,v in r.items()}),'%.0fs'%(time.time()-t0),flush=True)
