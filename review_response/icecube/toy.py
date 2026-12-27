"""Paper's criterion re-evaluated: smallest c_tautau that shifts a flavour fraction by 0.25 at 100 TeV, against source, ordering, sign, log."""
from npmod import *
E0=np.argmin(abs(ET-1e5)); 
def shift(M,s,c,x):
    e=1e14; h0=M*(1+s); f=[]
    for cc in (0,c): h=h0.copy(); h[2,2]-=2*cc*e*e; q=abs(np.linalg.eigh(h/np.abs(h).max())[1])**2; f.append(q@(q.T@np.array([x,1-x,0])))
    return abs(f[1]-f[0]).max()
CG=np.geomspace(1e-33,1e-25,1601)
def first(M,s,x,sg,thr=.25): 
    for c in CG:
        if shift(M,s,sg*c,x)>=thr: return c
    return np.nan
if __name__=='__main__':
    K=2*1e28*.01/(16*np.pi**2*V**2); l0,l1=np.log(1e10/125),ell(1e5,.01); P_=pmns(.3036,.51,.0217,1.2*np.pi); Mp=(P_*np.array([0,7.388e-5,2.509e-3]))@P_.conj().T
    print('paper inputs, x=1/3: c_crit for +c / -c: paper log %.2e / %.2e ; log with IR cut-off %.2e / %.2e ; no aligned term %.2e / %.2e'%tuple(first(Mp,K*l,1/3,sg) for l in(l0,l1,0) for sg in(1,-1)))
    for o in('NO','IO'):
        M=osc_set(NF6,o,1)[0]
        for x in(0,1/3,.5,1.): print(o,'x=%.2f'%x,'c_crit(+/-) with aligned term %.1e / %.1e ; without %.1e / %.1e'%tuple(first(M,s,x,sg) for s in(K*l1,0) for sg in(1,-1)),' largest shift reached +/-: %.2f / %.2f'%tuple(max(shift(M,0,sg*c,x) for c in np.geomspace(1e-32,1e-28,60)) for sg in(1,-1)))
