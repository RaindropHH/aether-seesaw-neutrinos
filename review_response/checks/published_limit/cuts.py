"""early switch-on: what if runs with c2/eta > 10^N were never completed (cost)? filter of the stored posterior samples"""
import numpy as np
D=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/review_response/published_limit/post/'
for w in ('early','earlyfix','late'):
  for d in ('BKP_hor','BKP+lens+DES+Pth_hor_desfull'):
    z=np.load(D+'massless_%s_%s.npz'%(w,d)); Y=z['Y'].reshape(-1,z['Y'].shape[-1]).astype(float); l,e=Y[:,7],Y[:,8]
    for N in (-1,0,1,2,3,4,99):
        k=l-e<N; q=np.quantile(l[k],.95); c,et=10**l[k],10**e[k]; G=1-(1-et/2)/(1+1.5*c)
        print('%-9s %-28s c2/eta<1e%-3d frac %.3f  logc2_95 %.2f mean %.2f  G95 %.2e P(c2>1e-3) %.3f'%(w,d,N,k.mean(),q,l[k].mean(),np.quantile(G,.95),(c>1e-3).mean()))
