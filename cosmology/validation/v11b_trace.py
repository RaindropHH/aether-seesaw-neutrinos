"""trace the 0.8 difference of v11: EFTCAMB code path in the GR limit, accuracy, turn-on, c14; CLASS high precision; which l"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json,subprocess,os; sys.path.insert(0,CROOT+'/setup'); from fitlib import *
from concurrent.futures import ThreadPoolExecutor
AE=F+'/class_aether'; TMP=__import__('tempfile').gettempdir()+'/'; g=json.load(open(TMP+'e0.json')); c=json.load(open(TMP+'e1.json'))
V={'GR flag0':(0,{}),'GR via Horava c2=1e-7':(0,{'c2':1e-7}),'GR via Horava c2=1e-7 acc2':(0,{'c2':1e-7,'acc':2.}),'GR flag0 acc2':(0,{'acc':2.}),
   'c2':(1,{}),'c2 acc2':(1,{'acc':2.}),'c2 on=1e-6':(1,{'ton':1e-6}),'c2 on=1e-8':(1,{'ton':1e-8}),'c2 c14=1e-4':(1,{'c14':1e-4}),'GR params, flag0 at c2 point':(1,{'c2':0})}
def go(a):
    i,(n,(b,v))=a; json.dump({**(c if b else g),**v},open(TMP+f'v{i}.json','w')); subprocess.run([__import__('sys').executable,'v11_eft_run.py',TMP+f'v{i}.json',TMP+f'v{i}.npz'],env={**os.environ,'OMP_NUM_THREADS':'4'})
if __name__=='__main__':
    with ThreadPoolExecutor(5) as p: list(p.map(go,enumerate(V.items())))
    Q=json.load(open('fitpts.json')); N=['GR massless','c2=2.5e-3, massless']; f=lambda q,x={}:{**{k:v for k,v in {**q['fixed'],**q['params']}.items() if k not in('non_linear','hmcode_version')},**x}
    hi={k:v for k,v in PREC['high'].items()}; pl=pool(3,8); ref={**f(Q[N[1]])}; ref.pop('100*theta_s'); ref.pop('ae_c2'); ref['h']=c['H0']/100
    T=pl.starmap(theory,[(f(Q[N[0]]),AE),(f(Q[N[1]]),AE),(ref,AE),(f(Q[N[0]],hi),AE),(f(Q[N[1]],hi),AE)],chunksize=1); L=Likes(['camspec','lowTT']); q=[Q[n]['nuis'] for n in N]
    def ch(i,t): L.set_theories([t]); return L.chi2s(q[i],t)['camspec']
    print('CLASS   GR %.3f  c2 %.3f  GR at c2 point %.3f   high: GR %.3f c2 %.3f'%(ch(0,T[0]),ch(1,T[1]),ch(1,T[2]),ch(0,T[3]),ch(1,T[4])))
    E={}
    for i,(n,(b,v)) in enumerate(V.items()):
        z=np.load(TMP+f'v{i}.npz'); l=z['lensed'][:4001]; t=dict(T[b]); t.update(tt=l[:,0],ee=l[:,1],bb=l[:,2],te=l[:,3]); E[n]=t; print('EFTCAMB %-32s camspec %.3f'%(n,ch(b,t)))
    def mix(i,A,B,keys):  t=dict(A); t.update({k:B[k] for k in keys}); return t
    print('c2 point: CLASS with EFTCAMB tt only %.3f, te only %.3f, ee only %.3f'%tuple(ch(1,mix(1,T[1],E['c2'],[k])) for k in ('tt','te','ee')))
    for nm,A,B in (('c2/GR response at the c2 point',(T[1],T[2]),(E['c2'],E['GR params, flag0 at c2 point'])),):
        for k in ('tt','ee'):
            r=A[0][k][2:2501]/A[1][k][2:2501]-B[0][k][2:2501]/B[1][k][2:2501]; print(nm,k,'CLASS-EFTCAMB in bands of 250 from l=2, mean/rms [1e-4]:',' '.join('%+.1f/%.1f'%(1e4*x.mean(),1e4*x.std()) for x in np.array_split(r,10)))
