"""Reference LCDM (massless nu, N_ur=3.044) from UNMODIFIED class_ref: thermal history, H, transfers, C_l, P(k). Run once; -> out/class_ref.npz"""
import sys,os; os.environ['OMP_NUM_THREADS']='10'
D=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,__import__('glob').glob(D+'/../class_ref/build/lib.*')[0])
import numpy as np; from classy import Class
base=dict(omega_b=.02237,omega_cdm=.12,h=.6736,N_ur=3.044,N_ncdm=0,T_cmb=2.7255,YHe=.2454,tau_reio=.0544,A_s=2.1e-9,n_s=.9649)
KT=np.array([1e-4,2e-4,5e-4,1e-3,2e-3,5e-3,1e-2,2e-2,5e-2,.1,.2,.3])
hp=dict(tol_background_integration=1e-10,tol_perturbations_integration=1e-6,tol_thermo_integration=1e-6,k_step_sub=.015,k_step_super=.0005,k_step_super_reduction=.1,perturbations_sampling_stepsize=.02,l_max_g=25,l_max_pol_g=20,l_max_ur=50,radiation_streaming_approximation=3,ur_fluid_approximation=3,start_small_k_at_tau_c_over_tau_h=.0004,start_large_k_at_tau_h_over_tau_k=.05,tight_coupling_trigger_tau_c_over_tau_h=.005,tight_coupling_trigger_tau_c_over_tau_k=.008,start_sources_at_tau_c_over_tau_h=.006,
  l_logstep=1.026,l_linstep=25,hyper_sampling_flat=12.,q_linstep=.24,q_logstep_spline=20.,l_switch_limber=40.,transfer_neglect_delta_k_S_t0=100.,transfer_neglect_delta_k_S_t1=100.,transfer_neglect_delta_k_S_t2=100.,transfer_neglect_delta_k_S_e=100.,transfer_neglect_late_source=3000.)
TK=['z','conf. time [Mpc]','x_e',"kappa' [Mpc^-1]",'exp(-kappa)','g [Mpc^-1]','Tb [K]','c_b^2']
def thermo(c):
    t=c.get_thermodynamics(); i=np.argsort(t['z']); return {k:np.array(t[k])[i] for k in TK}      # ascending z
if __name__=='__main__':
    c=Class(); c.set({**base,'output':'tCl,pCl,lCl,mPk,mTk,vTk','lensing':'no','l_max_scalars':2600,'P_k_max_1/Mpc':3.,'z_max_pk':100,'gauge':'synchronous',**hp}); c.compute()
    t=thermo(c); print(list(t)); b=c.get_background(); print(list(b)); o={'th_'+k:v for k,v in zip(['z','tau','xe','kd','exk','g','Tb','cb2'],[t[x] for x in TK])}
    o.update({'bg_z':b['z'],'bg_H':b['H [1/Mpc]'],'bg_tau':b['conf. time [Mpc]'],'bg_rg':b['(.)rho_g'],'bg_rur':b['(.)rho_ur'],'bg_rb':b['(.)rho_b']})
    cl=c.raw_cl(2600); o.update({'cl_'+k:cl[k] for k in cl}); kk=np.logspace(-4,0,400); o['pk_k']=kk; o['pk_z']=np.array([0,1,10,100.]); o['pk']=np.array([[c.pk_lin(k,z) for k in kk] for z in o['pk_z']])
    print(c.get_current_derived_parameters(['z_reio','tau_reio','100*theta_s','z_rec','rs_rec','YHe','conformal_age','sigma8'])); o['z_reio']=c.z_reio() if callable(getattr(c,'z_reio',None)) else c.get_current_derived_parameters(['z_reio'])['z_reio']; c.struct_cleanup()
    n=Class(); n.set({**base,'output':'tCl,mPk,mTk,vTk','P_k_max_1/Mpc':.5,'gauge':'newtonian','k_output_values':','.join('%g'%k for k in KT),**hp}); n.compute(); P=n.get_perturbations()['scalar']; print(list(P[0]))
    o['KT']=KT
    for i,p in enumerate(P):
        for k in p: o['pt%d_'%i+k]=p[k]
    r=Class(); rb={k:v for k,v in base.items() if k!='tau_reio'}
    def nr(**e): r.set({**rb,'reio_parametrization':'reio_none','output':'',**{k:hp[k] for k in ('tol_background_integration','tol_thermo_integration')},**e}); r.compute(); t=list(thermo(r).values()); r.struct_cleanup(); r.empty(); return t
    t=nr(); o['nr_z'],o['nr_xe'],o['nr_Tb'],o['nr_cb2']=t[0],t[2],t[6],t[7]
    t=nr(N_ur=3.3); o['n33_z'],o['n33_xe']=t[0],t[2]; r.set({**rb,'N_ur':3.3,'output':''}); r.compute(); q=r.get_background(); o['n33_bz'],o['n33_H']=q['z'],q['H [1/Mpc]']
    np.savez(D+'/out/class_ref.npz',**o)
