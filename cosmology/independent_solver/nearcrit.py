"""B as c2 -> c2_crit: response of u, potentials, and runaway below critical (finite c14) vs WKB."""
from nb import *; from multiprocessing import Pool
crit,zc=Model('B',MB,3e-3).c2crit(); Z=np.array([3400,1500,1090,800,500,350,264,200,100,30,10,3,1,0]); X=-np.log1p(Z); KK=(2e-5,5e-5,1e-4,2e-4,5e-4,1e-3,2e-3,5e-3,1e-2,.05)
E=(1e-5,1e-4,1e-3,1e-2,.03,.1,.25)
def f(a): e,k=a; M=Model('B',MB,crit*(1+e)); return gi(M.run(k,X,rtol=1e-9,atol=1e-10),k,M,X)
def g(a):
    r,k,c14=a; c2=crit*r; M=Model('B',MB,c2,c14=c14); xs=np.linspace(np.log(1/3000.),np.log(1/20.),4001); b=M.back(xs); De=c2*k*k/M.g-3*c2*b['dH']-b['K']*b['W0']; w=np.trapezoid(np.sqrt(np.maximum(-De/c14,0))/b['H'],xs)
    M0=Model('B',MB,crit*1.1,c14=c14); xx=np.linspace(np.log(1/2000.),np.log(1/25.),200); 
    try: o=gi(M.run(k,xx,rtol=1e-7,atol=1e-9),k,M,xx); o0=gi(M0.run(k,xx,rtol=1e-7,atol=1e-9),k,M0,xx); R=np.abs(o['thu_c']/np.abs(o0['thu_c']).max()); return w,np.log(R[-1]/ (np.abs(o0['thu_c'][-1])/np.abs(o0['thu_c']).max())),np.abs((o['phi']+o['psi'])/(o0['phi']+o0['psi'])-1).max()
    except RuntimeError as x: return w,np.nan,np.nan
if __name__=='__main__':
    with Pool(4) as p:
        J=[(e,k) for e in E for k in KK]; R=dict(zip(J,p.map(f,J,chunksize=1))); i=list(Z).index(264); fw=lambda d:d['phi']+d['psi']
        print(f'c2_crit(B)={crit:.6e} at z={zc:.0f}\nk [1/Mpc]                    '+' '.join('%9.0e'%k for k in KK))
        for e in E: print(f'c2/crit-1={e:<7g} max_z |thu_N|/k  '+' '.join('%9.2e'%(np.abs(R[e,k]['thu']).max()/k) for k in KK))
        for e in E[:-1]: print(f'c2/crit-1={e:<7g} max_z>=1090, all z of |d(phi+psi)|/max vs 1.25crit '+' '.join('%.0e/%.0e'%(lambda q:(q[:3].max(),q.max()))(np.abs(fw(R[e,k])-fw(R[E[-1],k]))/np.abs(fw(R[E[-1],k])).max()) for k in KK))
        for e in E: print(f'c2/crit-1={e:<7g} thu_c(z=264)/k '+' '.join('%+.2e'%(R[e,k]['thu_c'][i]/k) for k in KK),' min D_eff/D0 (k smallest) %.1e'%R[e,KK[0]]['Deff'].min())
        np.savez('out/nearcrit_B.npz',eps=np.array(E),k=np.array(KK),z=Z,crit=crit,**{q:np.array([[R[e,k][q] for k in KK] for e in E]) for q in ('phi','psi','thu','thu_c','Dcb_cdm','kS1','Deff')})
        J=[(r,k,c) for r in (.9,.97) for k in (2e-4,1e-3,5e-3) for c in (2e-5,2e-6,2e-7)]; print('below critical: c2/crit k c14 | WKB e-folds | measured ln growth of theta_u rel. to 1.1 crit | max d(phi+psi)/..')
        for a,q in zip(J,p.map(g,J,chunksize=1)): print('  %.2f %.0e %.0e | %.1f | %.1f | %.1e'%(*a,*q))
