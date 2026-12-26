from cmpl import *; import sys; sys.path.insert(0,F+'/setup'); import fitlib
p={**COS,'output':'tCl,pCl','modes':'s,t','r':.1,'l_max_scalars':500,'l_max_tensors':500,'tensor method':'exact'}
V=[('ur',{'N_ur':3.044}),("relic m'=0",{'ae_mprime':'0.'}),('B 2.6e-3',{**B,'ae_c2':2.6e-3}),('c2=2.6e-3',{'N_ur':3.044,'ae_c2':2.6e-3}),('B massless approx',{**B,'ae_c2':2.6e-3,'tensor method':'massless'})]
R=run([(AE,{**p,**v}) for _,v in V],10,5); l=np.arange(501)
for (n,_),r in zip(V,R): print('tensors, BB (l=5,80,400) change vs ur: %-20s'%n,r['error'][-200:] if 'error' in r else ' '.join('%s %+.2e/%+.2e/%+.2e'%(q,*[r['u_'+q][x]/R[0]['u_'+q][x]-1 for x in (5,80,400)]) for q in ('bb',)))
