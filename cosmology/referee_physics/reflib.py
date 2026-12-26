import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import os,sys
import numpy as np
R=CROOT; HERE=R+'/referee_physics'
for p in (R+'/setup',R+'/validation',HERE):
    if p not in sys.path: sys.path.insert(0,p)
import fitlib,aefit
_T0=fitlib.theory; AE=R+'/class_aether'
def theory(par,class_dir=AE):
    p=aefit.convert(par); t=_T0(p,class_dir)
    for e in (1e-9,1e-8,1e-7):
        if t is None or t['der'][5]>.5: break
        open(HERE+'/logs/zreio_failures.txt','a').write(repr(p)+chr(10)); t=_T0({**p,'omega_b':p['omega_b']*(1+e)},class_dir)
    else: t=None
    return t
def install(): fitlib.theory=theory; os.environ['PYTHONPATH']=':'.join((R+'/setup',R+'/validation',HERE))
import inspect
_src=inspect.getsource(fitlib.minimise); _new=_src.replace('if it and c0-cn<tol: break','if (it and c0-cn<tol) or abs(dx).max()<.6: break'); assert _new!=_src
exec(compile(_new,'minimise_earlystop','exec'),fitlib.__dict__)
