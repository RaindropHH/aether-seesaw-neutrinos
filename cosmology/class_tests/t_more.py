from cmpl import *; import sys; sys.path.insert(0,F+'/setup'); import fitlib
p={**COS,'output':'tCl,pCl','modes':'s,t','r':.1,'l_max_scalars':500,'l_max_tensors':500,'tensor method':'exact'}
V=[('ur',{'N_ur':3.044}),("relic m'=0",{'ae_mprime':'0.'}),('B 2.6e-3',{**B,'ae_c2':2.6e-3}),('c2=2.6e-3',{'N_ur':3.044,'ae_c2':2.6e-3}),('B massless approx',{**B,'ae_c2':2.6e-3,'tensor method':'massless'})]
R=run([(AE,{**p,**v}) for _,v in V],10,5); l=np.arange(501)
for (n,_),r in zip(V,R): print('tensors, BB (l=5,80,400) change vs ur: %-20s'%n,r['error'][-200:] if 'error' in r else ' '.join('%s %+.2e/%+.2e/%+.2e'%(q,*[r['u_'+q][x]/R[0]['u_'+q][x]-1 for x in (5,80,400)]) for q in ('bb',)))
q={**COS,**fitlib.BASE,**fitlib.PREC['high'],'l_max_scalars':4000,**B,'ae_c2':2.6e-3,'N_ncdm':1}; f={**q,**{'P_k_max_1/Mpc':1.}}; 
for k in fitlib.PREC['high']:
    if k not in fitlib.PREC['fit'] and k!='P_k_max_1/Mpc': f.pop(k,None)
g={**{k:v for k,v in q.items() if k[:3]!='ae_' and k!='N_ncdm'},'N_ur':3.044}; gf={**{k:v for k,v in f.items() if k[:3]!='ae_' and k!='N_ncdm'},'N_ur':3.044}
R=run([(AE,q),(AE,f),(REF,g),(REF,gf)],14,4); print('fit vs high precision, B: ',dif(R[1],R[0]),'\n                      GR: ',dif(R[3],R[2]),'\n times',[round(r['time'],1) for r in R])
a=(R[0]['l_tt']/R[2]['l_tt'])[2:2501]/(R[1]['l_tt']/R[3]['l_tt'])[2:2501]-1; print(' change of the B/GR ratio between the two settings: tt %.1e'%abs(a).max(),'ee %.1e'%abs((R[0]['l_ee']/R[2]['l_ee'])[2:2501]/(R[1]['l_ee']/R[3]['l_ee'])[2:2501]-1).max(),'pp %.1e'%abs((R[0]['l_pp']/R[2]['l_pp'])[2:2501]/(R[1]['l_pp']/R[3]['l_pp'])[2:2501]-1).max())
# first-order TCA and early sampling: same shift in GR?
h={**COS,**CL,**FIT,'N_ur':3.044}; R=run([(REF,h),(REF,{**h,'tight_coupling_approximation':2}),(REF,{**h,'tol_perturbations_integration':1e-7,'perturbations_sampling_stepsize':.05})],12); print('GR, first-order TCA:',dif(R[1],R[0]),'\nGR, tol 1e-7 + sampling .05:',dif(R[2],R[0]))
