"""effect of c2, of the B relics and of A on the observables. Baseline: GR, massless neutrinos N_eff=3.044. Same omega_b, omega_cdm, A_s, n_s, tau."""
from cmpl import *
ls=[2,10,30,100,220,500,1000,2000]; ks=[1e-3,1e-2,.1,.9]; cc=2.43849e-3
M=[('GR massless',{'N_ur':3.044}),('GR m=0.06',{'N_ur':2.0308,'N_ncdm':1,'m_ncdm':.06}),('c2=2.41e-3 only',{'N_ur':3.044,'ae_c2':2.41e-3}),('c2=1e-2 only',{'N_ur':3.044,'ae_c2':1e-2}),
 ('B c2=crit(1+1e-4)',{**B,'ae_c2':cc*1.0001}),('B c2=2.45e-3',{**B,'ae_c2':2.45e-3}),('B c2=2.6e-3',{**B,'ae_c2':2.6e-3}),('B c2=3e-3',{**B,'ae_c2':3e-3}),('B c2=5e-3',{**B,'ae_c2':5e-3}),('B c2=1e-2',{**B,'ae_c2':1e-2}),
 ('A c2=2.8e-4',{**A,'ae_c2':2.8e-4}),('A c2=2.41e-3',{**A,'ae_c2':2.41e-3})]
S={}
for tag in ('fixed h=0.6736','fixed 100theta_s=1.0411'):
    p={**COS,**CL,**FIT}
    if 'theta' in tag: p.pop('h'); p['100*theta_s']=1.0411
    R=run([(AE,{**p,**m}) for _,m in M],14,6); b=R[0]; print('\n=====',tag,' (percent change with respect to the first line; lensed C_l; TE: change/sqrt(TT EE))'); print('l =',ls,'; k =',ks,'/Mpc, z=0 linear P_cb (GR m=0.06: P_m)')
    for (n,_),r in zip(M,R):
        if 'error' in r: print(n,r['error'][-300:]); continue
        S[tag+'|'+n]=r; H=lambda q,Z: np.interp(np.log(1+Z),np.log(1+q['bg_z'][::-1]),q['bg_H [1|Mpc]'][::-1])
        print('%-18s H0=%.2f 100ths=%.5f rd=%.3f s8=%.4f Om=%.4f YHe=%.5f zre=%.2f %.0fs | dH/H%% z=0.3,0.5,1,2.33,20,1100,1e5: %s'%(n,r['h']*100,r['th'],r['rd'],r['s8'],r['Om'],r['YHe'],r['z_reio'],r['time'],' '.join('%+.2f'%(100*(H(r,Z)/H(b,Z)-1)) for Z in (.3,.5,1,2.33,20,1100,1e5))))
        if n=='GR massless': continue
        for q in ('tt','te','ee','pp'):
            nn=np.sqrt(b['l_tt']*b['l_ee']) if q=='te' else b['l_'+q]
            print('     %s '%q+' '.join('%+.2f'%(100*(r['l_'+q][l]-b['l_'+q][l])/nn[l]) for l in ls),end='')
        print('     Pk '+' '.join('%+.2f'%(100*(np.interp(np.log(k),np.log(b['kk']),r['plin0']/b['plin0'])-1)) for k in ks)+'   Pnl(k=.9) %+.2f'%(100*(r['pnl0']/b['pnl0'])[-3]-100),flush=True)
np.savez_compressed(H+'/results.npz' if isinstance(H,str) else F+'/class_tests/results.npz',**{k+'|'+q:v[q] for k,v in S.items() for q in ('l_tt','l_te','l_ee','l_pp','kk','plin0','pnl0')})
# transfer functions
p={**COS,**FIT,'output':'tCl,mPk','l_max_scalars':300,'k_output_values':'0.0003,0.002,0.02,0.2'}
T=[M[0],M[2],M[5],M[6],M[8],M[11]]; R=run([(AE,{**p,**m}) for _,m in T],14,6); print('\n===== transfer functions, fixed h: percent change of phi+psi [and of delta_cdm, Newtonian gauge], curvature normalised')
for (n,_),r in list(zip(T,R))[1:]:
    print(n)
    for i,k in enumerate((.0003,.002,.02,.2)):
        g=lambda q,m,Z: np.interp(np.log(1/(1+Z)),np.log(q[f'p{i}_a']),q[f'p{i}_{m}'])
        f=lambda q,Z:g(q,'phi',Z)+g(q,'psi',Z)
        print('   k=%-7g'%k+' '.join('z=%g: %+.2f [%+.2f]'%(Z,100*(f(r,Z)/f(R[0],Z)-1),100*(g(r,'delta_cdm',Z)/g(R[0],'delta_cdm',Z)-1)) for Z in (1100,100,20,3,1,0)))
