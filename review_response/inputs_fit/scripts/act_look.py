import sacc,numpy as np,sys
for f in sys.argv[1:]:
    s=sacc.Sacc.load_fits(f); print(f,s.metadata,len(s.mean))
    for dt in s.get_data_types():
        for tr in s.get_tracer_combinations(dt):
            l,m,i=s.get_ell_cl(dt,*tr,return_ind=True); w=s.get_bandpower_windows(i); print(dt,tr,len(l),l[0],l[-1],i[0],i[-1],w.values.min(),w.values.max(),w.weight.shape,w.weight.sum(0)[[0,1,-1]]); print('  ',np.round(l,1)[:12])
    C=s.covariance.covmat; e=np.linalg.eigvalsh(C/np.sqrt(np.outer(np.diag(C),np.diag(C)))); print('corr eig',e[:6],e[-3:],'asym',abs(C-C.T).max()/abs(C).max())
