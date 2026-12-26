from T import *; import re
P={'h':.68,'omega_b':.0223,'omega_cdm':.1194,'ae_c2':.003,**B,'output':'tCl,mPk','l_max_scalars':600,'k_output_values':'0.001,0.01,0.05','get_perturbations_in_current_gauge':'yes',
 'tol_perturbations_integration':1e-7,'perturbations_sampling_stepsize':.02}
r,=run([(AE,P)]); print(r.get('error'),r['time'],'c2crit',r['ae_c2_crit'],r['ae_z_crit'])
t=open(F+'/derive_action/reference_modes.out').read(); h=.68
z=r['bg_z']; H100=100/299792.458
f=lambda n,Z:np.interp(np.log(1+Z),np.log(1+z[::-1]),(r['bg_'+n]*1.)[::-1])
for l in t.split('H100^2]')[1].split('k=')[0].split('\n')[1:]:
    if not l.strip(): continue
    Z,H,rh,p,W=map(float,l.split())[0:5] if 0 else [float(x) for x in l.split()]
    a=1/(1+Z); N=[f'(.){{}}_ncdm[{i}]' for i in range(3)]
    R=sum(f(n.format('rho'),Z) for n in N)*a**4/H100**2; PP=sum(f(n.format('p'),Z) for n in N)*a**4/H100**2; w=f('(.)W_ae',Z)*a**4/H100**2
    print('%6g H %+.1e rho %+.1e P %+.1e W %+.1e'%(Z,f('H [1|Mpc]',Z)/H-1,R/rh-1,PP/p-1,w/W-1))
import scipy.interpolate as si
for i,b in enumerate(t.split('k=')[1:]):
    print('k',b.split('/')[0]); 
    for l in b.split('\n')[1:]:
        if not l.strip(): continue
        v=[float(x) for x in l.split()]; a=1/(1+v[0]); g=lambda n:float(si.interp1d(np.log(r[f'p{i}_a']),r[f'p{i}_{n}'],'cubic')(min(np.log(a),np.log(r[f'p{i}_a'][-1]))))
        c=[g(n) for n in ('eta','delta_cdm','delta_b','h_prime','theta_ae_syn','phi','psi')]
        print('%6g '%v[0]+' '.join('%s %+.1e'%(n,x/y-1) for n,x,y in zip(('eta','dc','db','hp','thu','phi','psi'),c,v[1:])))
