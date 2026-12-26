"""Reference numbers for cross-checking another code. B, c2=0.003, c14=0, h=.68 wb=.0223 wc=.1194, sync gauge, curvature eta(k->0)=1, primordial sign as CLASS."""
from aboltz import *; from multiprocessing import Pool
T=np.load(HERE+'/thermo.npz'); th=(T['x'],np.log(T['kd']),np.log(T['cs'])); c=Cosmo(mp=portal(.1),c2=.003,nq=16,thermo=th)
Z=np.array([1100,264,30,1,0.]); xo=-np.log1p(Z)
def f(k):
    m=Modes(c,k,ln=28,lg=16); x,y=m.run(min(1e-6,5e-9/k),1.,xo,rtol=1e-7,atol=1e-11); o=m.obs(x,y); return k,y[0],y[m.i['db']],o
if __name__=='__main__':
    print('omega_Lambda=%.8f tau0=%.4f Mpc'%(c.oL,c.tau(1.))); print('z  H[1/Mpc]  omega_nu(a) a^4 [relic rho/3M^2/H100^2]  P  W0 (same units, times a^4)')
    for z in Z: a=1/(1+z); r,P,W=c.rel(a); print(f'{z:6.0f} {c.calH(a)[0]/a:.8e} {r*a**4:.8e} {P*a**4:.8e} {W*a**4:+.8e}')
    with Pool(3) as P:
        for k,eta,db,o in P.map(f,[1e-3,1e-2,.05]):
            print(f'k={k}/Mpc:   z  eta  delta_c  delta_b  h_prime  theta_u  phi  psi')
            for i,z in enumerate(Z): print(f'{z:6.0f} '+' '.join(f'{v:+.6e}' for v in (eta[i],o['dcS'][i],db[i],o['hp'][i],o['thu'][i],o['phi'][i],o['psi'][i])))
