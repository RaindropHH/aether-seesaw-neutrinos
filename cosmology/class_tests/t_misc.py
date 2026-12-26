from cmpl import *; import sys
sys.path.insert(0,F+'/setup')
p={**COS,'output':''}
print('--- c2_crit vs the two derivations and with parameters (c2 of the run 0.003)')
Q=[('derive_covariant h.677 wb.0224 wc.12 (quoted 2.438e-3)',dict(h=.677,omega_b=.0224,omega_cdm=.12)),('derive_action h.68 wb.0223 wc.1194 (quoted 2.449e-3)',dict(h=.68,omega_b=.0223,omega_cdm=.1194)),('Planck-like',{}),('wc=.115',dict(omega_cdm=.115)),('wc=.125',dict(omega_cdm=.125)),('h=.72',dict(h=.72))]
R=run([(AE,{**p,**q,**B,'ae_c2':.003}) for _,q in Q]+[(AE,{**p,**A,'ae_c2':.003}),(AE,{**p,**B,'N_ncdm':1,'ae_c2':.003}),(AE,{**p,**B,'ae_c2':.003,'ncdm_N_momentum_bins':'30,30,30'}),(AE,{**p,'ae_mu0sq':.05,'ae_c2':.003}),(AE,{**p,'ae_mu0sq':.1,'ae_delta':.02,'ae_c2':.01})])
for n,r in zip([q[0] for q in Q]+['A','B one mean species','B 30 nodes','mu0^2=.05','delta=.02'],R): print('%-58s c2_crit=%.5e z=%.1f'%(n,r['ae_c2_crit'],r['ae_z_crit']) if 'error' not in r else n+r['error'][-300:])
cc=R[2]['ae_c2_crit']
print('--- stability error'); 
R=run([(AE,{**p,**B,'ae_c2':cc*(1+s)}) for s in (-1e-4,1e-4)]+[(AE,{**p,**B}),(AE,{**p,**B,'ae_c2':.0024,'100*theta_s':1.0417,'h':None}) if 0 else (AE,{**{k:v for k,v in p.items() if k!='h'},**B,'ae_c2':.0026,'100*theta_s':1.0417})])
for n,r in zip(('c2=crit(1-1e-4)','c2=crit(1+1e-4)','c2=0','100theta_s input'),R): print(n,'ERROR: '+r['error'][-330:] if 'error' in r else 'ok h=%.5f theta=%.6f Om=%.5f'%(r['h'],r['th'],r['Om']))
import fitlib
q={**fitlib.BASE,**fitlib.PREC['fit'],'100*theta_s':1.0417,'omega_b':.0224,'omega_cdm':.12,'A_s':2.1e-9,'n_s':.965,'tau_reio':.055,**B,'N_ncdm':1}
import os; os.environ['OMP_NUM_THREADS']='4'
print('fitlib.theory below c2_crit ->',fitlib.theory({**q,'ae_c2':2.3e-3},AE)); print('fitlib.theory above -> H0,Om,rd,s8.. ',fitlib.theory({**q,'ae_c2':2.5e-3},AE)['der'])
print('--- wrong use'); 
for r in run([(AE,{**p,**B,'ae_c2':.003,'m_ncdm':'.05,.05,.05'}),(AE,{**p,**B,'ae_c2':.003,'Omega_k':.01}),(AE,{**p,'ae_c2':.003,'output':'tCl','modes':'s','ic':'ad,cdi'}),(AE,{**p,**B,'ae_c2':.003,'ae_mprime':'.02'})]): print('  ',r.get('error','NO ERROR')[-200:].replace('\n',' '))
print('--- timing, fit precision, l_max 4000')
z={**{k:v for k,v in q.items()}}
for th in (2,4,14):
    m=14//th; L=[('B, 1 species',AE,{**z,'ae_c2':2.5e-3}),('B, 3 species',AE,{**{k:v for k,v in z.items() if k!='N_ncdm'},'ae_c2':2.5e-3}),('ref m06',REF,{**{k:v for k,v in z.items() if k[:3]!='ae_' and k!='N_ncdm'},**fitlib.NU['m06']})]
    R=run([a[1:] for a in L],14,min(3,m)) if m>1 else [run([a[1:]],14)[0] for a in L]; print(th if m>1 else 14,'threads',[(a[0],round(r['time'],1)) for a,r in zip(L,R)],flush=True)
