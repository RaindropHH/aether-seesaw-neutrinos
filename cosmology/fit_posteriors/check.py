"""emulator + vectorised likelihood against (a) held-out design runs through the stock-equivalent fitlib likelihoods"""
import sys; from fastlike import *
if __name__=='__main__':
    m=sys.argv[1]; hold=int(sys.argv[2]) if len(sys.argv)>2 else 30; t0=time.time()
    E=Emu(m,hold=hold); print(m,'train',E.n,'terms',E.B.K,'cond %.2g'%E.cond,'%.0fs'%(time.time()-t0)); rng=np.random.default_rng(0)
    for nm,keys in (('CMB+desi',COMBO['CMB']+['desi']),('P-ACT-L+desi',COMBO['P-ACT-L']+['desi']),('P18',['lowTT','lowEE','pliklite','pr3lens','sixdf','mgs','dr12','pantheon','jla'])):
        F_=Fast(keys,E); L=Likes(keys); 
        for tag,idx in (('train',range(0,10)),('held out',range(E.n,E.n+hold))):
            D=[]
            for i in idx:
                t=dict(np.load(E.files[i])); x=t.pop('x'); q={k:NUIS[k][0]+.5*NUIS[k][1]*rng.normal() for k in L.nuis}
                if L.fc or L.fl: L.set_theories([t])
                a=L.chi2s(q,t); b=F_.parts(x[None],{k:np.array([v]) for k,v in q.items()}); D.append([b[k][0]-a[k] for k in keys]+[abs(E.B.z(x)[0,:6]).max(),sum(a.values())])
            D=np.array(D); fin=np.isfinite(D).all(1); D=D[fin]
            print(' ',nm,tag,len(D),'rms per likelihood',dict(zip(keys,np.round(np.sqrt((D[:,:-2]**2).mean(0)),3))),'total rms %.3f max %.3f'%(np.sqrt((D[:,:-2].sum(1)**2).mean()),abs(D[:,:-2].sum(1)).max()),'typical chi2 %.0f'%np.median(D[:,-1]),flush=True)
        P=Post(F_); y=np.random.default_rng(1).normal(size=(256,P.d))*.3; t1=time.time(); [P.m2l(y) for _ in range(5)]; print('   evals/s %.0f'%(1280/(time.time()-t1)))
