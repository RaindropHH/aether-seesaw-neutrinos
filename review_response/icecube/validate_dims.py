"""Validation 3: weakest limit over x for a pure tau-tau operator of dimension 3-8, H = M^2/2E + (+-) k E^(d-3) P_tautau (sign -(-1)^d as in 2111.04654, k>=0).
Published (Table 1, BF>10): 2e-26, 2e-31, 2e-37, 3e-42, 3e-47, 2e-52 GeV^(4-d)."""
from npmod import *
from multiprocessing import Pool
M=osc_set(NF5,'NO',8); PUB={3:2e-26,4:2e-31,5:2e-37,6:3e-42,7:3e-47,8:2e-52}; XG=(.33,.42,.5); REL=np.geomspace(.03,300,17)
def one(a):
    d,x,r,v=a; k=PUB[d]*r; op=(1 if d%2 else -1)*k*ET**(d-3)*1e9                         # eV
    h=M[:,None]+0j*np.ones(len(ET))[None,:,None,None]; h=h.copy(); h[...,2,2]+=2*EV*op; h/=np.abs(h).max((-1,-2))[...,None,None]; q=np.abs(np.linalg.eigh(h)[1])**2
    f=(q@np.swapaxes(q,-1,-2))@np.array([x,1-x,0]); z=np.array([lnZf(Fof(avgcomp(u) if v else u)) for u in f]); return z.max()+np.log(np.exp(z-z.max()).mean())
if __name__=='__main__':
    job=[(d,x,r,v) for v in(0,1) for d in PUB for x in XG for r in np.r_[0,REL]]
    with Pool(3) as p: R=np.array(p.map(one,job)).reshape(2,6,len(XG),-1)
    for v,lab in enumerate(('local composition','averaged composition')):
        for i,d in enumerate(PUB):
            c=[]
            for j in range(len(XG)):
                b=R[v,i,j,0]-R[v,i,j,1:]; k=np.where((b[:-1]<np.log(10))&(b[1:]>=np.log(10)))[0]; c.append(np.nan if b[-1]<np.log(10) else np.exp(np.interp(np.log(10),b[k[-1]:k[-1]+2],np.log(REL[k[-1]:k[-1]+2]))))
            print('%-22s dim %d: mine/published at x=%s: '%(lab,d,XG),' '.join('%.2f'%q for q in c),'  weakest %.1f'%max(c))
