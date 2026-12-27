"""probability of c2 above given values in the computed posteriors, and what remains if the chain never enters c2>c_cut (test of 'the chains missed the peak')"""
import numpy as np
for w in ('late','mid','early','earlyfix'):
    for d in ('BKP_hor','BKP+lens+DES+Pth_hor_desfull'):
        z=np.load('post/massless_%s_%s.npz'%(w,d)); Y=z['Y'].reshape(-1,z['Y'].shape[-1]).astype(float); V=z['V'].ravel(); l=Y[:,7]; p=l<-2.9
        print(w,d,'P(c2>6.3e-4) %.3f P(c2>1e-3) %.3f P(c2>1.6e-3) %.3f'%tuple((l>np.log10(c)).mean() for c in (6.3e-4,1e-3,1.6e-3)),'| only c2<1.3e-3: 95%% of log c2 %.2f, mean chi2 %.2f, all %.2f'%(np.quantile(l[p],.95),V[p].mean(),V.mean()))
