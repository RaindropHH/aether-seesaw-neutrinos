"""Validation 2: the published c_tautau<2e-31 (BF>10, weakest over the source composition) under IceCube's assumptions: only the mass term,
normal ordering, NuFIT 5.0 errors with free delta_CP, c>=0, source (x:1-x:0). BF = evidence(c=0)/evidence(c), averaged over mixing parameters."""
from npmod import *
from multiprocessing import Pool
M=osc_set(NF5,'NO',24); CG=np.geomspace(1e-33,1e-29,17); XG=np.linspace(0,1,11)
def one(a):
    x,c,v=a; Pr=probs(M,np.zeros(len(ET)),c); f=fracs(Pr,x); z=np.array([lnZf(Fof(avgcomp(q) if v else q)) for q in f]); m=z.max(); return m+np.log(np.exp(z-m).mean())
if __name__=='__main__':
    job=[(x,c,v) for v in(0,1) for x in XG for c in np.r_[0,CG]]
    with Pool(6) as p: R=np.array(p.map(one,job)).reshape(2,len(XG),-1)
    B=R[...,:1]-R[...,1:]; np.savez(H+'/validate_limit.npz',B=B,CG=CG,XG=XG)
    def cross(b,l):
        i=np.where((b[:-1]<l)&(b[1:]>=l))[0]; 
        if b[-1]<l: return np.nan
        i=i[-1] if len(i) else -1
        return CG[0] if i<0 else np.exp(np.interp(l,b[i:i+2],np.log(CG[i:i+2])))
    for v,lab in enumerate(('composition at each energy','composition averaged over 60 TeV-2 PeV with E^-2.9')):
        print('==',lab); print('   x      c(BF=10)   c(BF=31.6)   ln BF at c=2e-31, 1e-30, 1e-29')
        for x,b in zip(XG,B[v]): print('  %.1f   %9.1e  %9.1e   '%(x,cross(b,np.log(10)),cross(b,np.log(31.6))),' '.join('%.2f'%np.interp(np.log(q),np.log(CG),b) for q in(2e-31,1e-30,1e-29)))
        print('  weakest over x (nan = no limit): BF>10: %.1e'%max(cross(b,np.log(10)) for b in B[v]))
