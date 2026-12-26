"""Total stress conservation along solutions, from CLASS synchronous output (CLASS density units, r=3a^2 x).
Aether stress is what remains when the c2 terms are moved to the matter side of the Einstein equations (GR left side, M^2 G = T_matter + T_u):
  drho_u = -(1/3a^2)[(g-1)H h' + 3 c2 H thu];  background rho_u = -(g-1) H^2/a^2, P_u = (g-1)(H^2+2H')/(3a^2)  [units: 3a^2 rho/2 = ...]
  (rho+P)theta_u-part = c2 k^2 Z/(3a^2), Z=h'/2+thu;   3a^2*3 dP_u = +[(g-1)(h''+2Hh') + 3c2(thu'+2H thu)];  shear_u=0
Tests (residual / largest term, 95th percentile, per range of a):
  E: d(drho_tot)/dtau + 3H(drho+dP)_tot + (rho+P)_tot h'/2 + Theta_tot = 0,    Theta = MOMENTUM density (the total tensor is symmetric)
  M: dTheta_tot/dtau + 4H Theta_tot - k^2 dP_tot + k^2 (rho+P)sigma = 0
  e: matter alone with Theta_flux = Theta + S/3a^2 and the work term W0 thu (S from the khronon equation)
dP_u is taken from drho_u, i.e. 'E' uses the trace equation; Mutations: same tests with W0 dropped, with the flux replaced by the momentum density, and with 0i sourced by the flux."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/class_tests'); from cmpl import *; from scipy.interpolate import CubicSpline as CS
ks=[3e-4,1e-3,3e-3,1e-2,.03]
p={**COS,**FIT,'output':'tCl','l_max_scalars':200,'k_output_values':','.join(map(str,ks)),'tol_perturbations_integration':1e-9,'tol_background_integration':1e-11,'perturbations_sampling_stepsize':.01,'radiation_streaming_approximation':3,'ncdm_fluid_approximation':3,'ae_streaming_approximation':0,'l_max_ncdm':20,'l_max_g':20,'l_max_pol_g':20,'N_ncdm':1,'tight_coupling_trigger_tau_c_over_tau_h':3e-3,'tight_coupling_trigger_tau_c_over_tau_k':5e-3}
W=[('B c2=1.001 crit',{**B,'ae_c2':0.0024384937*1.001}),('B c2=3e-3',{**B,'ae_c2':3e-3}),('B c2=3e-3, fit approximations (fluid, streaming)',{**B,'ae_c2':3e-3,'ae_streaming_approximation':1,'ncdm_fluid_approximation':2,'radiation_streaming_approximation':2,'l_max_ncdm':17,'l_max_g':40,'l_max_pol_g':60}),('A c2=1e-3',{**A,'ae_c2':1e-3})]
R=run([(AE,{**p,**v}) for _,v in W],24,4); rng=((3e-4,9e-4),(9e-4,3e-3),(3e-3,3e-2),(3e-2,.97))
for (n,v),r in zip(W,R):
    if 'error' in r: print(n,r['error'][-300:]); continue
    c2=v['ae_c2']; g=1+1.5*c2; print(n,'(time %.0fs)'%r['time']); z=r['bg_z']; u=z<1e7; x=-np.log1p(z[u]); s=lambda y:CS(x,y[u])
    lH=s(np.log(r['bg_H [1|Mpc]'])); rh=s((r['bg_(.)rho_tot'])*np.exp(-0*z)); P=s(r['bg_(.)p_tot']); Wb=s(r['bg_(.)W_ae'])
    for i,k in enumerate(ks):
        q=lambda m:r[f'p{i}_{m}']; t,a=q('tau [Mpc]'),q('a'); la=np.log(a); keep=np.r_[True,np.diff(t)>0]; d=lambda y:CS(np.log(t[keep]),y[keep])(np.log(t),1)/t
        H=a*np.exp(lH(la)); Hp=H*H*(1+lH(la,1)); f=3*a*a; RP=rh(la)+P(la); hp,th=q('h_prime'),q('theta_ae_syn'); Z=hp/2+th; hpp,thp=d(hp),d(th)
        dr,dp,Tm,sg=q('delta_rho_tot'),q('delta_p_tot'),q('rho_plus_p_theta_tot'),q('rho_plus_p_shear_tot'); W0=Wb(la)
        dru=-((g-1)*H*hp+3*c2*H*th)/f; dpu=((g-1)*(hpp+2*H*hp)+3*c2*(thp+2*H*th))/(3*f); Tu=c2*k*k*Z/f; RPu=-(g-1)*2*(H*H-Hp)/f
        S=(c2*(k*k+3*(H*H-Hp))-f*W0)*th+c2*k*k*hp/2; Tf=Tm+S/f
        E=[d(dr+dru),3*H*(dr+dru+dp+dpu),(RP+RPu)*hp/2,Tm+Tu]; Mm=[d(Tm+Tu),4*H*(Tm+Tu),-k*k*(dp+dpu),k*k*sg]
        e=lambda w,fl:[d(dr),3*H*(dr+dp),RP*hp/2,(Tf if fl else Tm),w*W0*th]
        def rs(L,ref=None): tot=sum(L); big=np.max(np.abs(ref or L),0); return ' '.join('%.0e'%(np.percentile(abs(tot[m]),95)/np.percentile(big[m],95)) if m.sum()>5 else '  -  ' for m in [(a>lo)&(a<hi) for lo,hi in rng])
        print('  k=%-6g E %s | M %s | e %s || mutated: no W0 %s ; flux=momentum %s'%(k,rs(E),rs(Mm),rs(e(1,1)),rs(e(0,1)),rs(e(1,0))))
