"""GR limit: c2=0, m'=0 (massless relics) against CAMB (synchronous; Newtonian is checked against synchronous in check_numeric.py)."""
import sys,time; from aboltz import *; from multiprocessing import Pool
T=np.load(HERE+'/thermo.npz'); th=(T['x'],np.log(T['kd']),np.log(T['cs']))
co=Cosmo(thermo=th,nq=5); a=T['a']; xo=np.log(a)
def f(j):
    i,G=j; k=T['ks'][i]; t0=time.time(); m=Modes(co,k,G,lg=16,ln=40); x,y=m.run(a0=min(1e-6,1e-4/k*1e-5*5),xout=xo,rtol=1e-6); o=m.obs(x,y); return k,G,o,T['ev'][i],time.time()-t0
if __name__=='__main__':
    print('tau0 here %.3f  CAMB %.3f Mpc'%(co.tau(1.),T['eta'][-1]))
    with Pool(6) as P:
        for k,G,o,ev,dt in P.map(f,[(i,G) for i in range(6) for G in 'S'],chunksize=1):
            dc=o['dcS']/ev[:,0]; W=(o['phi']+o['psi'])/2*k*k; s=abs(ev[:,2]).max()
            print(f'k={k:.4g} {G}: delta_c/CAMB z=0 {dc[-1]:+.5f}, range over a>1e-4 [{dc.min():+.5f},{dc.max():+.5f}]; max|Weyl-CAMB|/max = {min(abs(W-ev[:,2]).max(),abs(W+ev[:,2]).max())/s:.2e}  ({dt:.0f}s)',flush=True)
