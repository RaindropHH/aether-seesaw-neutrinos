"""TWO VERSIONS. kde=False: binned double cascades as in the public release. kde=True (default): the double-cascade term is replaced, as in the
IceCube flavour paper arXiv:2011.03561, by exp(-N) prod_events(sum_c N_c P_c), with the event densities taken from its Summary: "Double Double"
is ~80 times more likely from nu_tau than from nu_e or nu_mu, "Big Bird" ~3 (15) times more likely from nu_tau than from nu_e (nu_mu).
HESE-7.5 likelihood with an arbitrary energy-dependent flavour composition, from hese_templates.npz.
Likelihood per bin: L_eff of arXiv:1901.04645, as in the public release. Flux parameters: astrophysical norm and index, conventional
(1+-0.4), prompt (free, >=0), muon (1+-0.5). Detector systematics are kept at nominal (difference from the IceCube analysis)."""
import os; os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc,norm as gauss
H=os.path.dirname(os.path.abspath(__file__)); z=np.load(H+'/hese_templates.npz')
G=z['G']; TE=z['TE']; ET=np.sqrt(TE[1:]*TE[:-1]); data=z['data']; nG=len(G)
use=(z['W'].sum((0,1,3,4))+z['conv']+z['prompt']+z['muon'])>0; assert data[~use].sum()==0
W=z['W'][:,:,use].astype(np.float32); W2=z['W2'][:,:,use].astype(np.float32); K=data[use]; nB=use.sum()
W_=np.moveaxis(W,2,1).reshape(nG*nB,-1); W2_=np.moveaxis(W2,2,1).reshape(nG*nB,-1)      # (G*bin, sign*flavour*E)
BG={k:z[k][use].astype(float) for k in('conv','prompt','muon','conv2','prompt2','muon2')}
nE=int(z['nE']); full=np.where(use)[0]; dc=full>=20*nE; KDE=True
# event list: (energy bin, relative density for e,mu,tau). Composition seen by the event: average over MC double cascades within +-1 energy bin
EV=[]
for eb,wt in ((1,(1/80,1/80,1.)),(13,(1/3,1/15,1.))):          # Double Double 88 TeV, Big Bird 1.8 PeV
    q=dc&(abs((full-20*nE)%nE-eb)<=1); w=W[:,:,q].sum(2); n=w.sum((1,3))           # w[index,sign,flavour,E], n[index,flavour]
    EV.append((w/n[:,None,:,None],np.array(wt),n[:,2]))
hit0=np.where(K>0)[0]; hit1=np.where((K>0)&~dc)[0]
def templates(F):
    """F[sign,flavour,E]: composition times 3 (sum over flavours = 3). Returns mu,s2 on the (index,bin) grid for unit norm"""
    v=np.broadcast_to(F,(2,3,len(ET))).reshape(-1).astype(np.float32); F=v.reshape(2,3,-1); return (W_@v).reshape(nG,nB).astype(float),(W2_@(v*v)).reshape(nG,nB).astype(float),[np.maximum(((w*F).sum((1,3))@wt)*n,1e-30) for w,wt,n in EV]
def lnL(T,p):
    """p[...,5]=(norm,gamma,conv,prompt,muon); vectorised over leading axis"""
    p=np.atleast_2d(p); N,g,c,q,m=p.T; x=np.clip((g-G[0])/(G[1]-G[0]),0,nG-1.001); i=x.astype(int); f=(x-i)[:,None]
    mu=T[0][i]*(1-f)+T[0][i+1]*f; s2=T[1][i]*(1-f)+T[1][i+1]*f
    mu=N[:,None]*mu+c[:,None]*BG['conv']+q[:,None]*BG['prompt']+m[:,None]*BG['muon']+1e-12
    s2=(N**2)[:,None]*s2+(c**2)[:,None]*BG['conv2']+(q**2)[:,None]*BG['prompt2']+(m**2)[:,None]*BG['muon2']+1e-24
    hit=hit1 if KDE else hit0; Kh=K[hit]; b=mu/s2; a=mu*b+1; t=a*np.log1p(1/b); r=-(t[:,~dc]).sum(1)-(mu[:,dc].sum(1) if KDE else t[:,dc].sum(1))
    if KDE:
        for q in T[2]: r+=np.log(N*(q[i]*(1-f[:,0])+q[i+1]*f[:,0]))
    ah,bh=a[:,hit],b[:,hit]; r-=(Kh*np.log1p(bh)).sum(1)
    for j in range(Kh.max()): r+=(np.log(ah+j)*(Kh>j)).sum(1)
    return r-.5*((c-1)/.4)**2-.5*((m-1)/.5)**2
BND=[(.01,30),(1.8,4.),(0,3),(0,30),(0,3)]
def profile(F,p0=(6.,2.8,1.,.1,1.),full=False):
    T=templates(F); fun=lambda p:-lnL(T,p)[0]; best=None
    for s in (p0,(5.,2.6,1.,5.,1.)):
        o=minimize(fun,s,bounds=BND,method='L-BFGS-B',options=dict(ftol=1e-10)); best=o if best is None or o.fun<best.fun else best
    return (-best.fun,best.x) if full else -best.fun
# flux-nuisance integral by fixed quasi-random points (same points for all hypotheses). Priors: flat in norm, index, prompt.
_u=qmc.Sobol(5,seed=3).random(4096); PQ=np.c_[.5+15.5*_u[:,0],2.2+1.7*_u[:,1],np.clip(gauss.ppf(.0062+.9938*_u[:,2])*.4+1,0,3),20*_u[:,3],np.clip(gauss.ppf(.0228+.9772*_u[:,4])*.5+1,0,3)]
_pr=-.5*((PQ[:,2]-1)/.4)**2-.5*((PQ[:,4]-1)/.5)**2
def lnZ(F):
    v=lnL(templates(F),PQ)-_pr; m=v.max(); return m+np.log(np.exp(v-m).mean())
def const(fe,fm,ft): return np.broadcast_to(3*np.array([fe,fm,ft])[None,:,None],(2,3,len(ET)))
# ---- fast evidence: importance sampling around the flux posterior (same points for every hypothesis)
def _proposal(n=1024):
    v=lnL(templates(const(1/3,1/3,1/3)),PQ)-_pr; w=np.exp(v-v.max()); w/=w.sum(); i=[0,1,2,4]; m=w@PQ[:,i]; c=((PQ[:,i]-m)*w[:,None]).T@(PQ[:,i]-m); C=np.linalg.cholesky(1.7*c); tau=1.5*(w@PQ[:,3])
    u=qmc.Sobol(5,seed=5).random(n); g=gauss.ppf(np.clip(u[:,:4],1e-9,1-1e-9)); y=m+g@C.T; q=-tau*np.log(u[:,4]+1e-300); p=np.c_[y[:,0],y[:,1],y[:,2],q,y[:,3]]
    lq=-.5*(g**2).sum(1)-q/tau; ok=(p[:,0]>.1)&(p[:,1]>1.9)&(p[:,1]<3.95)&(p[:,2]>0)&(p[:,4]>0)&(p[:,3]<30); return p[ok],lq[ok]
PP,LQ=_proposal()
def lnZf(F):
    v=lnL(templates(F),PP)-LQ; m=v.max(); return m+np.log(np.exp(v-m).sum()/len(PP))
