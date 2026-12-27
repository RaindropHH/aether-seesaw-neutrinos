"""Condense the public HESE-7.5 Monte Carlo (github.com/icecube/HESE-7-year-data-release) into templates.
Output hese_templates.npz: for each analysis bin (cascade E x zenith, track E x zenith, double cascade E x length; binning of the release),
sum of w and w^2 per neutrino flavour, sign, true-energy bin and spectral index, plus atmospheric templates."""
import json,numpy as np,os
H=os.path.dirname(os.path.abspath(__file__)); D=H+'/src/hese/'; d={}
for f in ('observable','flux','truth'): d.update(json.load(open(D+f'HESE_mc_{f}.json')))
d={k:np.array(v,float) for k,v in d.items()}; LT=227708167.68
nE=int(np.ceil((np.log10(1e7/6e4))/.111)); EB=6e4*10**(.111*np.arange(nE+1)); ZB=np.arccos(np.linspace(-1,1,11))[::-1]; LB=10**np.linspace(1,3,21)
def index(o):
    E,z,l,m=(np.array(o[k],float) for k in('recoDepositedEnergy','recoZenith','recoLength','recoMorphology')); l=np.where(np.isfinite(l),l,-1)
    ie=np.digitize(E,EB)-1; iz=np.digitize(z,ZB)-1; il=np.digitize(l,LB)-1; ok=(E>=6e4)&(E<=1e7)&((m!=2)|((l>=10)&(l<=1000)))
    ib=np.where(m==0,iz*nE+ie,np.where(m==1,10*nE+iz*nE+ie,20*nE+np.clip(il,0,19)*nE+ie)); return np.where(ok,ib,-1).astype(int)
NB=40*nE; ib=index(d); obs=index(json.load(open(D+'HESE_data.json'))); data=np.bincount(obs[obs>=0],minlength=NB)
print('energy bins',nE,'analysis bins',NB,'data events',data.sum(),'cascades/tracks/double cascades',data[:10*nE].sum(),data[10*nE:20*nE].sum(),data[20*nE:].sum())
k=ib>=0; d={a:b[k] for a,b in d.items()}; ib=ib[k]; pid=d['primaryType'].astype(int); nu=np.isin(abs(pid),(12,14,16)); E=d['primaryEnergy']
TE=np.geomspace(3e4,3e8,81); fl=(abs(pid)-12)//2; sg=(pid<0).astype(int); it=np.digitize(E,TE)-1; print('neutrino events',nu.sum(),'muon events',(~nu).sum(),'outside true-energy grid',((it<0)|(it>79))[nu].sum(),'true energy range %.2e %.2e'%(E[nu].min(),E[nu].max()))
it=np.clip(it,0,79); G=np.arange(1.8,4.01,.1); W=np.zeros((len(G),2,NB,3,80)); W2=W.copy(); wl=d['weightOverFluxOverLivetime']*LT
key=np.ravel_multi_index((sg[nu],ib[nu],fl[nu],it[nu]),(2,NB,3,80))
for i,g in enumerate(G):
    w=wl[nu]*1e-18/6*(E[nu]/1e5)**-g; W[i]=np.bincount(key,w,2*NB*240).reshape(2,NB,3,80); W2[i]=np.bincount(key,w*w,2*NB*240).reshape(2,NB,3,80)
A={}
for nm,w in dict(conv=wl*(d['pionFlux']+d['kaonFlux'])*(E/2020.)**.05*d['conventionalSelfVetoCorrection'],prompt=wl*d['promptFlux']*(E/7887.)**.05*d['promptSelfVetoCorrection'],muon=d['muonWeightOverLivetime']*LT).items():
    w=np.where(np.isfinite(w),w,0); A[nm]=np.bincount(ib,w,NB); A[nm+'2']=np.bincount(ib,w*w,NB); print(nm,'events %.2f'%A[nm].sum())
g=W[9]; print('gamma=%.1f, norm 6, 1:1:1: astrophysical events %.1f, by flavour'%(G[9],6*g.sum()),6*g.sum((0,1,3)),'by morphology',[round(6*g[:,s].sum(),1) for s in(slice(0,10*nE),slice(10*nE,20*nE),slice(20*nE,None))])
np.savez_compressed(H+'/hese_templates.npz',W=W.astype(np.float32),W2=W2.astype(np.float32),G=G,TE=TE,data=data,nE=nE,**A)
