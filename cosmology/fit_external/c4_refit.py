"""Delta chi2 with the CMB+DESI spread of S8 added in quadrature (approximates a joint re-fit); also the same with the DES Y6 S8-Omega_m marginals used one-dimensionally only."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json,numpy as np; F=CROOT
z=np.load(F+'/setup/mcmc_CMB_desi_m06.npz',allow_pickle=True); d=z['der']; S=d[:,3]*np.sqrt(d[:,1]/.3); print('CMB+DESI LCDM .06 eV chain: S8 = %.4f +- %.4f'%(S.mean(),S.std())); s0=S.std()
exec(open('c2_chi2.py').read().split("O={'WL'")[0]); N=list(R); O={}
print('%-44s'%'(split WL error)^2 + (%.4f)^2'%s0,' '.join('%11s'%n for n in N))
for w,(m,u,l) in WL.items():
    O[w]={n:(R[n]['S8']-m)**2/((u if R[n]['S8']>m else l)**2+s0**2) for n in N}; print('%-44s'%w,' '.join('%11.2f'%O[w][n] for n in N),'  B1e-4 - (.06 eV, massless, massless+c2) = %+.2f %+.2f %+.2f'%tuple(O[w]['B x=1e-4']-O[w][q] for q in N[:3]))
T=[w for w in WL if 'KiDS-Legacy' in w or 'NLA' in w or 'n(z)' in w]; W=sum(1/np.mean(WL[w][1:])**2 for w in T); mb=sum(WL[w][0]/np.mean(WL[w][1:])**2 for w in T)/W
print('naive mean of KiDS-Legacy, DES Y6 shear NLA, HSC Y3+DESI: S8=%.4f +- %.4f'%(mb,W**-.5)); c={n:(R[n]['S8']-mb)**2/(1/W+s0**2) for n in N}; print('  chi2:',{n:round(v,2) for n,v in c.items()}); O['naive mean']=c
json.dump(dict(sigma_S8_CMB_DESI=s0,chi2=O,mean=(mb,W**-.5)),open('out/c4_refit.json','w'),indent=1)
