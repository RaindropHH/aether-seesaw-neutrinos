"""SN chi2 as a function of the effective density parameter Om_eff=F*(ob+oc)/h^2 (checked: this is der[1] of the CLASS runs to 1e-15): Pantheon and JLA stock likelihoods"""
import sys; R=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology'; sys.path.insert(0,R+'/fit_posteriors')
from fastlike import *
e=Emu('massless'); L=Likes(['pantheon','jla']); o={}
D=[np.load(f) for f in e.files[:200]]; Om=np.array([d['der'][1] for d in D]); c2=np.array([d['x'][6] for d in D]); F=1/(1+1.5*c2)
for k in ('pantheon','jla'):
    y=[]
    for d in D: L.prov.t=d; y.append(-2*float(np.squeeze(L.o[k].logp())))
    y=np.array(y)
    for n,x in (('Om',Om),('F Om',F*Om)): p=np.polyfit(x-.3,y,4); print(k,n,'rms',(y-np.polyval(p,x-.3)).std())
    o[k]=np.polyfit(Om-.3,y,4); print(k,'min',y.min())
np.savez(HERE_OUT if 'HERE_OUT' in globals() else __import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/review_response/published_limit/sn_poly.npz',**o)
