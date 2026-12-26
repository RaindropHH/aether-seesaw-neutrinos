"""LCDM massless: CLASS vs EFTCAMB(EFTflag=0) at identical parameters, linear spectra"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/setup')
from fitlib import *
d=np.load(F+'/setup/eftcamb_out/lcdm_eftflag0.npz')
b={**BASE,**PREC['high'],**NU['massless'],'non_linear':'none','H0':67.36,'omega_b':.02237,'omega_cdm':.12,'A_s':2.1e-9,'n_s':.9649,'tau_reio':.0544,'YHe':.2454}; b.pop('hmcode_version')
t=theory(b); print(dict(zip(DER,t['der'])))
for l in (2,5,10,30,100,220,500,1000,1500,2000,2500): print(l,*['%+.5f'%(t[k][l]/d['lensed'][l,j]-1) for k,j in (('tt',0),('ee',1))],'pp %+.5f'%(t['pp'][l]/d['lens_potential'][l,0]-1) if l<2000 else '')
