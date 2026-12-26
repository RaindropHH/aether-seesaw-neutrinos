"""Largest natural Lambda over (delta, mu0^2) with the c2 that frame stability needs at each point; c14=2e-7, s_T=1, xi=0."""
from lib import *
import lib
Lg=np.geomspace(1e5,1e17,4801); TG=TR(np.log(Lg)); XG=X0(Lg)
def lam_fast(row,vec,lim,sgn=0):
    v=XG*(TG[:,row,:]@vec); v=np.abs(v) if sgn==0 else np.maximum(sgn*v,0); k=np.argmax(v>lim); return Lg[k] if v[k]>lim else Lg[-1]
def lim2(sch,c2,c14,d,cc,sT=1.,NS=3,xi=0.):
    a,b,k=coef(sch,c2,c14,xi,sT); vec=np.array([a-b,a,0.]); pos=(TR(np.log(1e10))@vec)[1]>0
    kt=k+(2*d*NS/6 if sch in('O4','k') else 0)
    return dict(tau=lam_fast(0,vec,cc),egam=lam_fast(1,vec,LIM['gam_fast'] if pos else LIM['e_fast']),nue=lam_fast(2,vec,LIM['nu_fast'],-1),
      c13=M*np.sqrt(16*np.pi**2*(LIM['c13p'] if kt>0 else LIM['c13m'])/abs(kt)),ksc=float(ksc(c2,c14,sT**2*c14)))
Z=g['Z']; TZ=g['T0']*(1+Z); HU=np.array([g['hub'](q) for q in Z]); DEN=3*g['M']**2*HU[:,0]**2*np.abs(HU[:,1]); TAU=np.geomspace(1e-8,1e10,1500)
def table(d):      # W = -(1/pi^2) sum T^3 m' G_d(T/m'), G_d(tau)=int F(x) d2E(x tau,1,d)
    G_=np.array([np.sum(g['FX']*g['d2E'](g['X']*q,1.,d))*g['dX'] for q in TAU])
    return lambda mu:max(0,(-(TZ**3/np.pi**2)*sum(q*np.interp(np.log(TZ/q),np.log(TAU),G_) for q in g['portal'](d,mu) if q>0)/DEN).max())
KEYS=('tau','egam','nue','c13','ksc')
if __name__=='__main__':
    for sch in ('O4','k','c2','LV'):
        a=lim2(sch,2.758e-4,2e-7,.01,2.99e-29); b=limits(sch,2.758e-4,2e-7,.01,2.99e-29); print('fast against bisection',sch,' '.join('%s %.3f'%(k,a[k]/b[k]) for k in KEYS))
    print('tabulated c2 against rev_tilt.py:',[ '%.4f'%(table(d)(m)/c2req(d,m)) for d,m in ((.01,0.),(.01,.1),(1e-6,1.),(.05,5.),(1e-7,1e-3))])
    dg=np.geomspace(1e-7,1e-1,61); mg=np.r_[0,np.geomspace(1e-4,10,51)]
    TB=[table(d) for d in dg]; C2=np.array([[f_(m) for f_ in TB] for m in mg]); cc=np.array([ccrit(d) for d in dg]); SM=np.array([[Smp(d,m) for d in dg] for m in mg]); G={}
    for sch in ('O4','k','c2','LV'):
        A=np.zeros(C2.shape+(5,))
        for i in range(len(mg)):
            for j in range(len(dg)): o=lim2(sch,max(C2[i,j],2.1e-7),2e-7,dg[j],cc[j]); A[i,j]=[o[k] for k in KEYS]
        G['L_'+sch]=A
    np.savez(H+'/grid.npz',d=dg,m=mg,creq=C2,ccrit=cc,Sm=SM,keys=KEYS,**G)
    J=[int(np.argmin(abs(np.log(dg/x)))) for x in (2e-6,1e-5,1e-4,1e-3,1e-2,.05)]; I=[0]+[int(np.argmin(abs(mg-x))) for x in (1e-3,1e-2,.1,1,10)]
    print('columns delta',['%.1e'%x for x in dg[J]],' rows mu0^2',['%.1e'%x for x in mg[I]])
    f=lambda A,s='%8.1e':'\n'.join('   '+' '.join(s%A[i,j] for j in J) for i in I)
    print('c2 required'); print(f(C2))
    for sch in ('O4','k','c2','LV'):
        A=G['L_'+sch]; print(sch,'Lmax, all'); print(f(A.min(-1))); print(sch,'Lmax without the flavour criterion'); print(f(A[...,1:].min(-1)))
    ok=(dg>=2e-6)&(dg<=.05)
    for sch in ('O4','k','c2','LV'):
        A=G['L_'+sch].min(-1)[:,ok]; w=(C2[:,ok]<.095); print(sch,'range of Lmax over 2e-6<delta<0.05, mu0^2<10, c2<0.095: %.1e to %.1e ; fraction above 2.2e8 GeV: %.2f, above 1e7: %.2f'%(A[w].min(),A[w].max(),(A[w]>2.2e8).mean(),(A[w]>1e7).mean()))
    print('largest c2 on the grid %.3g; mu0^2 at which c2 required = 6.3e-4 / 1.6e-3 at delta=0.01:'%C2.max(),[float('%.2g'%np.interp(np.log(q),np.log(C2[1:,J[4]]),mg[1:])) for q in (6.3e-4,1.6e-3)],' delta column',dg[J[4]])
