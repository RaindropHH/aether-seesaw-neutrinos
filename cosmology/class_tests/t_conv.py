from cmpl import *; import sys
p={**COS,**CL,**FIT,**B,'ae_c2':2.6e-3}
no={'ae_streaming_approximation':0,'ncdm_fluid_approximation':3}
hi={**no,'l_max_ncdm':45}
V=[('sync fit precision',{}),('sync default approximations',{k:CL[k] if k in CL else v for k,v in {}.items()}),
('relic fluid+streaming off, l_max_ncdm=45',hi),('streaming off, fluid on',{'ae_streaming_approximation':0}),('streaming on, fluid off, l_max 45',{'ncdm_fluid_approximation':3,'l_max_ncdm':45}),
('l_max_ncdm=8',{'l_max_ncdm':8}),('l_max_ncdm=30',{'l_max_ncdm':30}),('q nodes 6',{'ncdm_N_momentum_bins':'6,6,6'}),('q nodes 10',{'ncdm_N_momentum_bins':'10,10,10'}),('q nodes 20',{'ncdm_N_momentum_bins':'20,20,20'}),('q nodes 30',{'ncdm_N_momentum_bins':'30,30,30'}),
('fluid trigger 60',{'ncdm_fluid_trigger_tau_over_tau_k':60.}),('fluid trigger 100',{'ncdm_fluid_trigger_tau_over_tau_k':100.}),('tol 1e-6',{'tol_perturbations_integration':1e-6}),('tol 1e-7, sampling .05',{'tol_perturbations_integration':1e-7,'perturbations_sampling_stepsize':.05}),('ndf15',{'evolver':1}),
('one species, mean m\'',{'N_ncdm':1}),('first_order TCA (CLASS)',{'tight_coupling_approximation':2}),
('Newtonian, l_max_ncdm=45',{'gauge':'newtonian','l_max_ncdm':45}),('Newtonian, l_max_ncdm=60',{'gauge':'newtonian','l_max_ncdm':60}),('sync no relic approx, l_max 60',{**no,'l_max_ncdm':60})]
V=[v for v in V if v[0]!='sync default approximations']
R=run([(AE,{**p,**v}) for _,v in V],14,7)
print('B, c2=%g, fixed h. c2_crit=%.5e at z=%.0f'%(p['ae_c2'],R[0]['ae_c2_crit'],R[0]['ae_z_crit']))
for (n,_),r in zip(V,R): print('%-42s %5.1fs  '%(n,r['time']),dif(r,R[0]),flush=True)
i=[n for n,_ in V].index('Newtonian, l_max_ncdm=60'); print('Newtonian(60) vs sync no relic approx(60):',dif(R[i],R[-1])); print('  unlensed',dif(R[i],R[-1],'u'))
