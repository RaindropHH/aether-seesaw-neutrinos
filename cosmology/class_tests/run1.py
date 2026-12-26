"""run1.py <class_dir> <json in> <npz out>: one CLASS run in its own process (helper). keys of the json: par (CLASS input), want (list)"""
import sys,json,glob,time,numpy as np
cd,fi,fo=sys.argv[1:4]; sys.path.insert(0,glob.glob(cd+'/build/lib.*')[0]); import classy
assert classy.__file__.startswith(cd)
J=json.load(open(fi)); c=classy.Class(); t0=time.time(); o={}
try:
    c.set(J['par']); c.compute(); o['time']=time.time()-t0
    out=str(J['par'].get('output','')); lm=int(J['par'].get('l_max_scalars',2500))
    if 'Cl' in out:
        x=c.raw_cl(lm); o.update({'u_'+k:x[k] for k in ('tt','te','ee','bb','pp','tp') if k in x})
        if J['par'].get('lensing')=='yes': x=c.lensed_cl(lm); o.update({'l_'+k:x[k] for k in ('tt','te','ee','bb','pp')})
    if 'mPk' in out:
        kk=np.logspace(-4,np.log10(.999*float(J['par'].get('P_k_max_1/Mpc',1.))),200); o['kk']=kk
        for z in J.get('zpk',[0.]):
            o['plin%g'%z]=np.array([c.pk_lin(k,z) for k in kk])
            if J['par'].get('non_linear'): o['pnl%g'%z]=np.array([c.pk(k,z) for k in kk])
        o['s8']=c.sigma8()
    b=c.get_background(); o.update({'bg_'+k.replace('/','|'):v for k,v in b.items()})
    if 'k_output_values' in J['par']:
        for i,p in enumerate(c.get_perturbations()['scalar']): o.update({f'p{i}_{k}':v for k,v in p.items()})
    o['h']=c.h(); o['Om']=c.Omega_m(); o['th']=c.theta_s_100(); o['rd']=c.rs_drag()
    names=['YHe','z_reio']+(['ae_c2_crit','ae_z_crit'] if 'aether' in cd else [])
    for n,v in c.get_current_derived_parameters(names).items(): o[n]=v
except classy.CosmoError as e: o['error']=str(e); o['time']=time.time()-t0
np.savez(fo,**o)
