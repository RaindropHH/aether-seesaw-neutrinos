"""convergence with rho=c2/eta at c2=4e-3 (eta small), and single-thread times"""
from emdesign import *
g=one(np.r_[X0,1e-9,0],1e-2)
J=[(lr,w) for w in ('late','early') for lr in (0.,1.,1.7,2.3,2.7)]
def f(j): 
    r=10**j[0]; e=4e-3/r; return one(np.r_[X0,.006+e/2,j[0]],TON[j[1]],timeout=100)
for j,a in zip(J,ThreadPool(12).map(f,J)): print(j,'eta %.1e %.0fs'%(a['eta'],a['t']),np.round([100*(a[k][l]/g[k][l]-1) for k,l in (('tt',5),('tt',30),('tt',220),('tt',1000),('ee',400),('pp',50),('pp',400))],3) if 'tt' in a else a['err'],a.get('s8'))
