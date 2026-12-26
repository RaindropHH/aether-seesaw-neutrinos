"""differences C_l(ton=.01)-C_l(ton=1e-8) from EFTCAMB at the first 48 massless design points (eta=1e-4, linear lensing)"""
from eftrun import *
import glob
for i in range(48):
    o=HERE+'pairs/%04d.npz'%i
    if os.path.exists(o): continue
    d=np.load(R+'/fit_posteriors/design/massless/%04d.npz'%i); x=d['x']; H0=float(d['der'][0]); a=run(x,H0,1e-2,eta=1e-4,acc=1.); b=run(x,H0,1e-8,eta=1e-4,acc=1.); g=run(x,H0,None,acc=1.)
    np.savez(o,x=x,H0=H0,**{k+n:v for n,q in (('_late',a),('_early',b),('_gr',g)) for k,v in q.items()}); print(i,flush=True)
