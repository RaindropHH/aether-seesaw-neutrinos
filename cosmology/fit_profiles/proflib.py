"""Shared helpers. theory(): fitlib.theory + 'ae_x' (aefit.convert) + 'Alens_smooth' (lensing amplitude that acts on the smoothing of
TT,TE,EE only: CLASS A_L is used for the lensed spectra and C_l^phiphi is divided by it afterwards)."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import os,sys
import numpy as np
R=CROOT; HERE=R+'/fit_profiles'
for p in (R+'/setup',R+'/validation',HERE):
    if p not in sys.path: sys.path.insert(0,p)
import fitlib,aefit
import inspect
# stop when the surrogate step is < 0.6 h: 30 fits with the original rule (repeat the stencil) then changed chi2 by <=.003
_src=inspect.getsource(fitlib.minimise); _new=_src.replace('if it and c0-cn<tol: break','if (it and c0-cn<tol) or abs(dx).max()<.6: break'); assert _new!=_src
exec(compile(_new,'minimise_earlystop','exec'),fitlib.__dict__)
fitlib.PK=HERE+'/packages'  # own copy of the CamSpec data: cobaya takes a file lock on its cache, which another job held
_T0=fitlib.theory; AE=R+'/class_aether'
def theory(par,class_dir=AE):
    p=aefit.convert(par); a=p.pop('Alens_smooth',None)
    if a is not None: p['A_L']=float(a)
    t=_T0(p,class_dir)
    # GUARD: at isolated points CLASS returns z_reio=0 (no reionisation) without an error, see logs/glitch*.  A relative shift of 1e-9 cures it.
    for e in (1e-9,1e-8,1e-7,1e-6):
        if t is None or (np.isfinite(t['der'][5]) and t['der'][5]>.5): break
        open(HERE+'/logs/zreio_failures.txt','a').write(repr(p)+chr(10)); t=_T0({**p,'omega_b':p['omega_b']*(1+e)},class_dir)
    else: t=None
    if t is not None and a is not None: t['pp']=t['pp']/float(a)
    return t
def install():
    fitlib.theory=theory; os.environ['PYTHONPATH']=':'.join((R+'/setup',R+'/validation',HERE))
