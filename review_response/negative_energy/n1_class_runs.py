"""Patched CLASS (class_aether, unmodified) with other momentum grids, quadratures, l_max, tolerances and closures. B and A.
Reference: fit settings (14 Gauss-Laguerre nodes, l_max_ncdm 17, fluid per q after k tau>31, streaming). Prints the largest relative change of C_l and P(k).
P(k) is given at z=0 and at a redshift just after rho_nu=0 (B: z=30, A: z=2). usage: n1_class_runs.py B|A ; 6 threads in total"""
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology/class_tests')
from cmpl import *
m=sys.argv[1]; zx={'B':30.,'A':2.}[m]; ns={'B':1,'A':3}[m]; c2={'B':2.6e-3,'A':3e-4}[m]
l3=lambda x:','.join([str(x)]*ns)
p={**COS,**CL,**FIT,**{'B':B,'A':A}[m],'ae_c2':c2,'N_ncdm':ns,'z_max_pk':zx+1}
no={'ae_streaming_approximation':0,'ncdm_fluid_approximation':3}
V=[('reference',{})]
V+=[('Laguerre %d nodes'%n,{'ncdm_N_momentum_bins':l3(n)}) for n in (6,10,11,13,20,30,40)]
V+=[('trapezoid %d nodes, q<=%d'%(n,q),{'ncdm_quadrature_strategy':l3(3),'ncdm_N_momentum_bins':l3(n),'ncdm_maximum_q':l3(q)}) for n,q in ((60,18),(120,20))]
V+=[('trapezoid on infinite range, 60 nodes',{'ncdm_quadrature_strategy':l3(2),'ncdm_N_momentum_bins':l3(60)})]
V+=[('l_max_ncdm=30',{'l_max_ncdm':30}),('l_max_ncdm=45',{'l_max_ncdm':45}),('streaming off, fluid on',{'ae_streaming_approximation':0}),
('fluid trigger k tau>60, l_max 45',{'ncdm_fluid_trigger_tau_over_tau_k':60.,'l_max_ncdm':45}),('tolerance 1e-6',{'tol_perturbations_integration':1e-6}),('tolerance 1e-7',{'tol_perturbations_integration':1e-7}),('integrator ndf15',{'evolver':1}),
('full hierarchy at all times, l_max 45',{**no,'l_max_ncdm':45}),('full hierarchy, l_max 45, 30 nodes',{**no,'l_max_ncdm':45,'ncdm_N_momentum_bins':l3(30)})]
if len(sys.argv)>2: V=[V[0]]+[v for v in V[1:] if sys.argv[2] in v[0]]
R=run([(AE,{**p,**v},{'zpk':[0.,zx]}) for _,v in V],6,3)
print('%s, c2=%g, %d species; max relative change. columns: l=2-29, l=30-2500 (lensed TT, TE, EE, lensing), P_lin and P_nonlin at z=0, P_lin at z=%g'%(m,c2,ns,zx))
for (n,_),r in zip(V,R):
    print('%-38s %5.0fs '%(n,r['time']),dif(r,R[0]),'| Plin(z=%g) %.1e'%(zx,abs(r['plin%g'%zx]/R[0]['plin%g'%zx]-1).max()) if 'error' not in r and 'error' not in R[0] else '',flush=True)
