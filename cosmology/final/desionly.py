"""DESI DR2 BAO alone: smallest chi2 for flat matter + Lambda (free Omega_m, h*rd). Same for all models here: at z<2.4 relic energy scales as matter and c2 only rescales G_cosmo."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,os; sys.path.insert(0,CROOT+'/setup')
from fitlib import *
from scipy.optimize import minimize
from scipy.integrate import quad
L=Likes(['desi']); lk=L.o['desi']
def chi(p):
    Om,hr=p; rd=147.5; h=hr/rd/1.; Or=9.2e-5/.47
    E=lambda z:np.sqrt(Om*(1+z)**3+1-Om); c=299792.458
    H0_=100*h; DM=np.array([quad(lambda x:1/E(x),0,z)[0]*c/H0_ for z in ZBAO]); t={'DAb':DM/(1+ZBAO),'Hb':np.array([E(z) for z in ZBAO])*H0_/c,'der':np.array([0,0,rd])}
    L.prov.t=t; L.prov.p={}; return -2*float(np.squeeze(lk.logp()))
r=minimize(chi,[.297,101.5],method='Nelder-Mead',options=dict(xatol=1e-5,fatol=1e-5)); print('DESI alone chi2min %.3f at Omega_m %.4f h*rd %.2f'%(r.fun,*r.x))
