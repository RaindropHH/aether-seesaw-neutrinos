"""public 2019 code, with and without the Hdot correction, against the audited EFTCAMB installed (Horava H1 model of Table I)"""
from oldcamb import *; from emdesign import FIX
E=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology/fit_posteriors/eft/'; g=run(eft=False); tl=np.array([2,5,10,20,30,50,100,200,300]); pl=np.array([10,50,200,400])
for t in (1e-8,1e-2):
    z=np.load(E+'fb_H1_%g.npz'%t); print('on at',t,'installed   ',np.round(100*z['tt'][tl-2],2),np.round(100*z['pp'][pl-2],2),np.round(100*z['ee'][tl-2],2))
    for n,s in (('public',SRC),('public+fix',FIX)): a=run(lam=.004,eta=.01,ton=t,src=s); print('          %-13s'%n,*[np.round(100*(a[k][l]/g[k][l]-1),2) for k,l in (('tt',tl),('pp',pl),('ee',tl))])
