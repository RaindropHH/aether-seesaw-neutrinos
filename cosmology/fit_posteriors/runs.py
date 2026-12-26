"""chains + evidences. usage: runs.py <regex on job name>. output chains/<job>.npz and .json; existing ones are kept."""
import re; from fastlike import *
PL=['lowTT','lowEE','pliklite']
def des(D): return ((D[:,3]*np.sqrt(D[:,1]/.3)-.783)/.023)**2+((D[:,1]-.264)/.0255)**2   # DES Y1 3x2pt (1708.01530): S8, Omega_m, Gaussian stand-in
DATA={'CMB+desi':(COMBO['CMB']+['desi'],[]),'P-ACT-L+desi':(COMBO['P-ACT-L']+['desi'],[]),'CMB':(COMBO['CMB'],[]),'P-ACT-L':(COMBO['P-ACT-L'],[]),
 'P18':(PL,[]),'P18+pr3lens':(PL+['pr3lens'],[]),'P18+pr3lens+pantheon':(PL+['pr3lens','pantheon'],[]),'P18+pr3lens+jla':(PL+['pr3lens','jla'],[]),
 'P18+pr3lens+pantheon+desy1':(PL+['pr3lens','pantheon'],[('desy1',des)]),'P18+pr3lens+jla+desy1':(PL+['pr3lens','jla'],[('desy1',des)]),
 'P18+pr3lens+oldbao':(PL+['pr3lens','sixdf','mgs','dr12'],[]),'P18+pr3lens+desi':(PL+['pr3lens','desi'],[]),'P18+actlens':(PL+['actlens'],[]),'P18+actlens+desi':(PL+['actlens','desi'],[]),
 'camspec':(['lowTT','lowEE','camspec'],[]),'camspec+pr3lens':(['lowTT','lowEE','camspec','pr3lens'],[])}
FB=['P18','P18+pr3lens','P18+pr3lens+pantheon','P18+pr3lens+jla','P18+pr3lens+pantheon+desy1','P18+pr3lens+jla+desy1']
MAIN=['CMB+desi','P-ACT-L+desi']
J=[]   # (data, emulator, c2 mode, mnu mode, late?)
for d in MAIN+['CMB']:
    for m in ('massless','m06','mnu'): J+=[(d,m,'free','free',0),(d,m,0.,'free',0)]
    J+=[(d,'B','free','',0),(d,'B','crit','',0)]
for d in list(DATA)[3:]:
    for m in ('massless','m06','mnu'): J+=[(d,m,'free','free',0),(d,m,0.,'free',0)]
    if d not in('P-ACT-L',): J+=[(d,'B','free','',0)]
for d in FB+['P18+pr3lens+oldbao','P18+pr3lens+desi','CMB+desi','CMB']:
    J+=[(d,m,'free','free',1) for m in ('massless','m06','mnu')]
for d in ('P18','P18+pr3lens+pantheon+desy1','P18+pr3lens+jla+desy1'): J+=[(d,m,'free','free',2) for m in ('massless','m06')]
def jn(j): return '%s__%s__%s%s'%(j[0],j[1],'c2free' if j[2]=='free' else 'c2crit' if j[2]=='crit' else 'c2=%g'%j[2],['','__late','__pub'][j[4]])
def late(E):
    """add the EFTCAMB difference C_l(switch-on a=.01)-C_l(1e-8) to the emulator"""
    f=sorted(glob.glob(HERE+'/eft/pairs/????.npz')); D=[np.load(a) for a in f]; X=np.array([d['x'] for d in D]); Z=E.B.z(np.c_[X,np.full(len(X),.0)] if E.B.d==8 else X); v=Z[:,6]
    idx=E.B.T.index; ft=[[()],[(6,)],[(6,6)]]+[[(i,)] for i in range(6)]; up=lambda t:tuple(sorted(t+(6,))); ft=[t[0] for t in ft]
    ev=lambda t:np.prod([Z[:,i] for i in t],0) if t else np.ones(len(Z)); A=np.stack([(1+v)*ev(t) for t in ft],1); P=np.linalg.pinv(A); o={}
    for k in CL:
        n=E.C[k].shape[1]; Y=np.array([d[k+'_late']-d[k+'_early'] for d in D]); lm=2650; Y[:,lm:]=0; c=P@Y; o[k]=np.std((Y-A@c)[:,2:2500])/np.std(Y[:,2:2500])
        for j,t in enumerate(ft):
            q=np.zeros(n); q[:min(n,Y.shape[1])]=c[j][:n]
            if k=='pp' : q[lm:]=0
            E.C[k][idx(t)]+=q; E.C[k][idx(up(t))]+=q
    print('late: %d pairs, relative residual of the fit'%len(f),{k:round(v,3) for k,v in o.items()},flush=True); E.basis_dicts=[{k:E.C[k][j] for k in CL} for j in range(E.B.K)]; return E
def pub(E):
    """TT response as in the published Fig.1 (see eft/alpha.py): TT -> TT + alpha(l) c2 TT_fid"""
    z=np.load(HERE+'/eft/alpha.npz'); f=E(np.r_[X0,1e-9,.0][:E.B.d])['tt']; d=np.zeros(len(f)); d[2:2501]=z['alpha']*f[2:2501]*C2MAX/2
    for t in ((),(6,)): E.C['tt'][E.B.T.index(t)]+=d
    E.basis_dicts=[{k:E.C[k][j] for k in CL} for j in range(E.B.K)]; return E
if __name__=='__main__':
    os.makedirs(HERE+'/chains',exist_ok=True); EM={}; FL={}
    for j in J:
        n=jn(j); out=HERE+'/chains/'+n
        if not re.search(sys.argv[1],n) or os.path.exists(out+'.json'): continue
        k=(j[1],j[4])
        if k not in EM: EM[k]=[lambda e:e,late,pub][j[4]](Emu(j[1]))
        if (j[0],)+k not in FL: FL={(j[0],)+k:Fast(DATA[j[0]][0],EM[k],extra=DATA[j[0]][1])}
        P=Post(FL[(j[0],)+k],c2=j[2],mnu=j[3]); t=time.time(); print(n,P.d,flush=True); r=sample(P,nstep=6000 if j[0] in MAIN or P.d>12 else 3000); lnZ,e=evidence(P,r)
        X,Q,q=P.split(r['Y']); D=P.f.der(X); ib=np.argmin(r['v']); _,o,_,_=P.m2l(r['Y'][ib:ib+1],parts=True)
        # units: remove the arbitrary scaling of the 6 common parameters and nuisance (same for all models); c2 and mnu volumes are put in physical units
        vol=(np.log(1e-3) if 6 in P.free else 0)+(np.log(.05) if 7 in P.free else 0)
        json.dump(dict(job=n,lnZ_unnorm=float(lnZ+vol),lnZ_err=float(e),Rm1=float(r['Rm1']),neff=float(r['neff']),drift=float(r['drift']),accept=float(r['acc']),chi2min_sampled=float(r['v'].min()),best={a:float(b) for a,b in zip(names(j[1]),X[ib])},parts={a:float(b[0]) for a,b in o.items()},nuis=P.nu),open(out+'.json','w'),indent=1)
        s=slice(None,None,4); np.savez_compressed(out+'.npz',X=X[s].astype('f8'),q=q[s].astype('f4'),der=D[s].astype('f4'),v=r['v'][s],c2=X[:,6].astype('f4')); print('   lnZ %.3f+-%.3f  %.0fs'%(lnZ+vol,e,time.time()-t),flush=True)
