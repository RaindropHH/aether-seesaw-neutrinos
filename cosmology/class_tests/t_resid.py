"""residuals of the Einstein equations that CLASS does not use in synchronous gauge"""
from cmpl import *; from scipy.interpolate import CubicSpline as CS
ks=[1e-4,1e-3,1e-2,.05]
p={**COS,**FIT,'output':'tCl','l_max_scalars':300,'k_output_values':','.join(map(str,ks)),'P_k_max_1/Mpc':.2,'tol_perturbations_integration':1e-8,'perturbations_sampling_stepsize':.01}; p.pop('P_k_max_1/Mpc')
W=[('GR',{'N_ur':3.044,'ae_c2':1e-12}),('c2=2.41e-3, massless',{'N_ur':3.044,'ae_c2':2.41e-3}),('B c2=2.5e-3',{**B,'ae_c2':2.5e-3}),('B c2=2.5e-3, no relic fluid/streaming',{**B,'ae_c2':2.5e-3,'ae_streaming_approximation':0,'ncdm_fluid_approximation':3,'l_max_ncdm':45}),('B c2=1e-2',{**B,'ae_c2':1e-2}),('A c2=2.41e-3',{**A,'ae_c2':2.41e-3})]
R=run([(AE,{**p,**v}) for _,v in W],14,6); H100=100/299792.458
print("(a few output points around the switch of the photon streaming approximation at a~0.1 give larger values in GR too: spline derivative across a jump)\ntrace: g(h''+2Hh')-2k^2 eta+3c2(thu'+2H thu)+9a^2 dP=0 (CLASS density units), 95th percentile of |residual| over that of the largest term;  shear: alpha'+... as d(alpha)/dtau / alpha' - 1\nranges of a: [1e-5,1e-4] [1e-4,9e-4] [9e-4,1e-2] [1e-2,1]")
for (n,v),r in zip(W,R):
    if 'error' in r: print(n,r['error'][-300:]); continue
    c2=v['ae_c2']; g=1+1.5*c2; print(n)
    zz=r['bg_z']; u=zz<1e7; lH=CS(-np.log(1+zz[u]),np.log(r['bg_H [1|Mpc]'][u]))
    for i,k in enumerate(ks):
        q=lambda m:r[f'p{i}_{m}']; t=q('tau [Mpc]'); a=q('a'); H=a*np.exp(lH(np.log(a))); x=np.log(t); o1=[];o2=[]
        d=lambda y:CS(x,y)(x,1)/t
        T=[g*(d(q('h_prime'))+2*H*q('h_prime')),-2*k*k*q('eta'),3*c2*(d(q('theta_ae_syn'))+2*H*q('theta_ae_syn')),9*a*a*q('delta_p_tot')]
        tot=sum(T); big=np.max(np.abs(T),0); e=d(q('alpha'))-q('alpha_prime'); Hal=H*abs(q('alpha'))
        for lo,hi in ((1e-5,1e-4),(1e-4,9e-4),(9e-4,1e-2),(1e-2,.99)):
            m=(a>lo)&(a<hi); f=lambda y:np.percentile(abs(y[m]),95) if m.sum()>5 else np.nan
            o1.append(f(tot)/f(big)); o2.append(f(e)/np.sqrt(f(Hal)**2+f(q('alpha_prime'))**2)); 
        print('  k=%g  trace '%k+' '.join('%.0e'%u for u in o1)+'   shear '+' '.join('%.0e'%u for u in o2))
