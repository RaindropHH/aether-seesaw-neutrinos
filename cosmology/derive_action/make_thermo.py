"""opacity and c_s^2 table from CAMB (standard massless-nu LCDM, same wb,wc); saved as thermo.npz. Also reference CAMB transfer data for the GR check."""
import camb,numpy as np
p=camb.CAMBparams(); p.set_cosmology(H0=68,ombh2=.0223,omch2=.1194,mnu=0,num_massive_neutrinos=0,nnu=3.044,tau=.055,TCMB=2.7255); p.set_accuracy(AccuracyBoost=2,lAccuracyBoost=2); p.WantTransfer=True; p.set_matter_power(redshifts=[0.],kmax=2)
r=camb.get_background(p); a=np.geomspace(1e-8,1,6000); eta=r.conformal_time(1/a-1)
b=r.get_background_time_evolution(eta,['x_e','opacity','cs2b'],format='dict')
ks=np.array([3e-4,1e-3,3e-3,1e-2,3e-2,.1]); z=1/np.geomspace(1e-4,1,60)-1; r=camb.get_results(p)
ev=r.get_redshift_evolution(ks,z,['delta_cdm','etak','Weyl','a','delta_photon','delta_neutrino'],lAccuracyBoost=4)
np.savez('thermo.npz',x=np.log(a),kd=np.maximum(b['opacity'],1e-30),cs=np.maximum(b['cs2b'],1e-30),ks=ks,a=1/(1+z),ev=ev,eta=eta); print(ev.shape,b['opacity'][[0,3000,-1]],b['cs2b'][[0,3000,-1]],camb.__version__)
