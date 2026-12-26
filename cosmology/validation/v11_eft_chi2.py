"""Delta chi2(c2=2.5e-3 best fit - GR best fit), standard massless neutrinos, linear lensing: CLASS spectra against EFTCAMB spectra"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json,subprocess,os; sys.path.insert(0,CROOT+'/setup'); from fitlib import *
AE=F+'/class_aether'; TMP=__import__('tempfile').gettempdir()+'/'
if __name__=='__main__':
    Q=json.load(open('fitpts.json')); N=['GR massless','c2=2.5e-3, massless']; pr=[]
    for i,n in enumerate(N):
        q=Q[n]; x=q['params']; J=dict(c2=q['fixed'].get('ae_c2',0),H0=q['derived']['H0'],YHe=q['derived']['YHe'],ob=x['omega_b'],oc=x['omega_cdm'],tau=x['tau_reio'],As=np.exp(x['ln10^{10}A_s'])*1e-10,ns=x['n_s']); json.dump(J,open(TMP+f'e{i}.json','w')); pr.append(subprocess.Popen([__import__('sys').executable,'v11_eft_run.py',TMP+f'e{i}.json',TMP+f'e{i}.npz'],env={**os.environ,'OMP_NUM_THREADS':'10'}))
    [p.wait() for p in pr]; os.environ['OMP_NUM_THREADS']='12'; pl=pool(2,12); f=lambda q:{k:v for k,v in {**q['fixed'],**q['params']}.items() if k not in('non_linear','hmcode_version')}
    T=pl.starmap(theory,[(f(Q[n]),AE) for n in N]); L=Likes(COMBO['CMB']); R={}
    for i,n in enumerate(N):
        z=np.load(TMP+f'e{i}.npz'); t=dict(T[i]); l=z['lensed'][:4001]; t.update(tt=l[:,0],ee=l[:,1],bb=l[:,2],te=l[:,3],pp=z['pp'][:4001])
        for nm,u in (('CLASS',T[i]),('EFTCAMB',t)): L.set_theories([u]); R[n,nm]=np.array([L.chi2s(Q[n]['nuis'],u)[k] for k in L.keys]); print(n,nm,np.round(R[n,nm],2),round(R[n,nm].sum(),2))
    for nm in ('CLASS','EFTCAMB'): d=R[N[1],nm]-R[N[0],nm]; print('Delta chi2',nm,np.round(d,3),round(d.sum(),3))
