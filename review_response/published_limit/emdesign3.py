"""third design, early switch-on only: khronon speed^2 = c2/eta between 0.08 and 1 (resonance with the photon-baryon sound waves). files 2000+. usage: emdesign3.py <n> <nproc>"""
from pubfit import *
from emdesign import job,TON
from multiprocessing.pool import ThreadPool
from scipy.stats import qmc
n,np_=int(sys.argv[1]),int(sys.argv[2]); u=qmc.Sobol(2,seed=5).random(128)[:n]; rng=np.random.default_rng(3); D=HERE+'/design/massless_early'; J=[]
for i in range(n): A=.0015+.0095*u[i,0]; lr=-1.1+1.1*u[i,1]; x=np.r_[X0+SL*A+SC*rng.normal(size=6)*1.2,A,lr]; x[5]=max(x[5],.012); J.append((i,x,1e-8,D+'/%04d.npz'%(2000+i)))
print('DONE3',sum(ThreadPool(np_).imap_unordered(job,J)))
