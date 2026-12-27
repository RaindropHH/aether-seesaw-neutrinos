"""Main scan: evidence ratio (HESE-7.5, method of 2111.04654) and MESE-2025 test statistic for c_tautau of both signs with the aligned term.
usage: scan.py out.npz mode ; result arrays [config, x, c]"""
import sys
from npmod import *
from contours import MESE,MESES
from multiprocessing import Pool
import hese_like as h
h.PP=h.PP[:420]; h.LQ=h.LQ[:420]
XG=np.array([0,.15,.25,1/3,.42,.5,.6,.75,.9,1.]); NC=17; REL=np.geomspace(.01,100,NC)
EM=np.geomspace(5e3,1e7,34)                                                                                    # MESE energies, GeV
SIG=np.exp(np.interp(np.log(EM),np.log([1e3,1e4,1e5,1e6,1e7]),np.log([6.7e-36,4.7e-35,1.9e-34,6.3e-34,1.8e-33])))   # CC cross-section shape, proxy for a starting-event effective area
FL=np.where(EM<10**4.5,(EM/10**4.5)**-1.76,(EM/10**4.5)**-2.81); WM=FL*SIG*EM; WM/=WM.sum()                      # broken power law of 2510.24957
OSC={}
def osc(o,k):
    if (o,k) not in OSC: OSC[o,k]=osc_set(NF6,o,16) if k=='std' else osc_set(NF6,o,16,freedcp=True,octant=True)
    return OSC[o,k]
def sa(E,d,r,kap,mode):
    if d==0: return np.zeros(len(E))
    l=np.array([ell(e,d) for e in E]) if mode=='loop' else np.full(len(E),np.log(1e10/125)); l=r*l if kap is None else l-kap; return 2*(E*1e9)**2*d*l/(16*np.pi**2*V**2)
def cunit(d,r):
    """the c that equals the atmospheric splitting at 100 TeV: d31/2E^2 x (1+s)"""
    return 2.513e-3/(2*1e28)*(1+(2*1e28*d*abs(r)*ell(1e5,d)/(16*np.pi**2*V**2) if d>0 else 0))
def pr2(M2,E,s,c):
    e=E*1e9; H_=M2[:,None]*(1+s)[None,:,None,None]; H_=H_.copy(); H_[...,2,2]-=2*c*e**2; H_/=(np.abs(H_).max((-1,-2))+1e-300)[...,None,None]; q=np.abs(np.linalg.eigh(H_)[1])**2; return q@np.swapaxes(q,-1,-2)
def one(a):
    o,k,d,r,kap,sg,c=a; M=osc(o,k); m='loop'; P1=pr2(M,ET,sa(ET,d,r,kap,m),sg*c); P2=pr2(M,EM,sa(EM,d,r,kap,m),sg*c); out=[]
    for x in XG:
        s=np.array([x,1-x,0]); f=P1@s; z=np.array([lnZf(Fof(q)) for q in f]); mx=z.max(); g=np.einsum('e,neb->nb',WM,P2@s)
        fh=np.einsum('e,neb->nb',(w:=np.where((ET>6e4)&(ET<2e6),ET**-1.9*np.interp(ET,EM,SIG),0))/w.sum(),f).mean(0)
        out.append([mx+np.log(np.exp(z-mx).mean()),MESE(g).min(),MESES(g).min(),*fh])
    return out
def run(cfg,name):
    """cfg: list of (ordering, oscset, delta, r, kappa, sign, c unit)"""
    job=[]; nul=sorted({(q[0],q[1]) for q in cfg}); job=[(o,k,0,0,None,1,0.) for o,k in nul]+[(*q[:6],q[6]*R_) for q in cfg for R_ in REL]
    with Pool(6) as p: R=np.array(p.map(one,job,chunksize=2))
    n=len(nul); N={q:R[i] for i,q in enumerate(nul)}; R=R[n:].reshape(len(cfg),NC,len(XG),-1); C=np.array([[q[6]*z for z in REL] for q in cfg]); lb=np.array([[N[q[0],q[1]][i,0]-R[j,:,i,0] for i in range(len(XG))] for j,q in enumerate(cfg)])   # ln BF [cfg,x,c]
    np.savez(H+'/'+name,cfg=np.array([str(q) for q in cfg]),C=C,lnBF=lb,TS=np.moveaxis(R[...,1],2,1),TSs=np.moveaxis(R[...,2],2,1),f=np.moveaxis(R[...,3:6],2,1),XG=XG,null=np.array([N[q[0],q[1]] for q in cfg]))
if __name__=='__main__':
    w=sys.argv[1]
    if w=='r': run([(o,'std',.01,r,None,s,cunit(.01,r)) for o in('NO','IO') for s in(1,-1) for r in(1,.3,.1,.03,0)],'scan_r.npz')
    if w=='d': run([(o,'std',d,1,None,s,cunit(d,1)) for o in('NO',) for s in(1,-1) for d in(2e-6,1e-4,1e-3,5e-2)],'scan_d.npz')
    if w=='o': run([(o,'wide',.01,r,None,s,cunit(.01,r)) for o in('NO','IO') for s in(1,-1) for r in(1,)],'scan_o.npz')
    if w=='k': l0=ell(1e5,.01); run([(o,'std',.01,1,l0*(1-r),s,cunit(.01,max(abs(r),.05))) for o in('NO',) for s in(1,-1) for r in(.1,0,-.1,-1)],'scan_k.npz')
    if w=='k2': l0=ell(1e5,.01); run([('NO','std',.01,1,l0*(1-r),s,cunit(.01,.05)) for s in(1,-1) for r in(.02,.04,.06)],'scan_k2.npz')
