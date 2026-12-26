"""silent z_reio=0 check of the stencil of every one-iteration fit made without the guard (their centre is start_used), and of all final points. thermodynamics only"""
import os; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
from run import *; from fitlib import H0,pool
def zr(p):
    import glob; q=glob.glob(AE+'/build/lib.*')[0]; q in sys.path or sys.path.insert(0,q); import classy
    p=aefit.convert(p); p={a:b for a,b in p.items() if a not in('output','lensing','non_linear','hmcode_version','P_k_max_1/Mpc','l_max_scalars','Alens_smooth','A_L')}
    c=classy.Class(); c.set(p)
    try: c.compute(level=['thermodynamics']); r=c.get_current_derived_parameters(['z_reio'])['z_reio']
    except Exception as e: r=str(e)[-150:]
    c.struct_cleanup(); c.empty(); return r
if __name__=='__main__':
    D=load_all(); J=[]; bad=[n for n,r in D.items() if r['derived']['zreio']<.5]; print('final points with z_reio<.5:',bad)
    for n,r in D.items():
        if len(r['history'])>1: continue
        x=r['start_used']; h={**H0,**{a:v[1] for a,v in r['job']['free'].items()},**r['job'].get('h',{})}; f=r['fixed']
        J.append((n,'centre',{**f,**x})); J+=[(n,k+s,{**f,**x,k:float(x[k]+(1 if s=='+' else -1)*h[k])}) for s in '+-' for k in x]
    print(len(D),'fits,',len({j[0] for j in J}),'one-iteration,',len(J),'runs',flush=True); pl=pool(int(sys.argv[1]),1); Z=pl.map(zr,[j[2] for j in J],chunksize=4)
    b=[(j[0],j[1],z) for j,z in zip(J,Z) if isinstance(z,str) or z<.5]; print('bad stencil points:',len(b)); [print(x) for x in b]
    from collections import Counter; mis=[(n,round(r['chi2_total_smooth_lowE']-r['history'][-1][1],3)) for n,r in D.items() if abs(r['chi2_total_smooth_lowE']-r['history'][-1][1])>.08]; print('real - surrogate > .08:',mis)
