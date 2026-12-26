"""Does the likelihood depend on lambda-1 below 1e-5 when eta is allowed up to the published 95% limit (2e-3)? EFTCAMB Horava, early switch-on."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/fit_posteriors/eft')
from eftrun import run; import numpy as np
x=lambda c:[None,.02237,.12,3.045,.965,.0544,c]; g=run(x(0),67.8,None,acc=1.); l=np.arange(len(g['tt'])); lm=2000
def cv(a,b):   # cosmic-variance chi2 fsky=.6 between two TT,EE spectra (H0 fixed), plus lensing response at L=200
    s=0
    for k in ('tt','ee'): r=a[k][2:lm]/b[k][2:lm]-1; r=r-0*r; s+=(.6*(2*l[2:lm]+1)/2*r**2*np.where(l[2:lm]>(1400 if k=='ee' else 1900),0,1)).sum()
    return s
P={}
for eta in (2e-3,3e-4,1e-5):
    for c in (1e-12,1e-9,1e-7,1e-6,1e-5,1e-4,1e-3):
        try: a=run(x(c),67.8,1e-5,eta=eta,acc=1.)
        except Exception as e: print(eta,c,'fail',str(e)[:80]); continue
        P[eta,c]=a; b=P[eta,1e-12] if (eta,1e-12) in P else a
        print('eta %.0e lam-1 %.0e  vs GR: TT(l=10) %+.2f%% TT(200) %+.2f%% pp(200) %+.2f%%  ideal-CV chi2 vs lam-1=1e-12 at same eta: %.2f ; vs GR %.1f'%(eta,c,100*(a['tt'][10]/g['tt'][10]-1),100*(a['tt'][200]/g['tt'][200]-1),100*(a['pp'][200]/g['pp'][200]-1),cv(a,b),cv(a,g)),flush=True)
