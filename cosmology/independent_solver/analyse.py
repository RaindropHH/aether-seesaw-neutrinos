from nb import *; import glob,sys
names=['c2only_0.0003','c2only_0.001','c2only_0.00241','c2only_0.0026','c2only_0.003','c2only_0.005','c2only_0.01','B_0.0026','B_0.003','B_0.005','A_0.0003','A_0.001','Bcrit_x1.0001','Bcrit_x1.01']
g=np.load('out/cl_GR.npz'); G=np.load('out/model_GR.npz'); l=g['l']; s=[2,5,10,20,30,60,100,220,500,1000,1500,2000,2500]; gi_=lambda a,L:np.exp(np.interp(L,l,np.log(a)))
R=lambda c,a:[100*(gi_(c[a],L)/gi_(g[a],L)-1) for L in s]
sm=lambda c,a,lo,hi:100*np.mean([gi_(c[a],L)/gi_(g[a],L)-1 for L in range(lo,hi)])
print('C_l model/GR-1 [%], fixed h, own recombination\nl'.ljust(26),' '.join('%7d'%q for q in s))
for a in ('tt','ee','pp_limber'):
    print(a.upper())
    for n in names+['c2only_0.01_fixedxe','B_0.003_fixedxe','B_0.0026_fixedtheta','B_0.003_fixedtheta','A_0.001_fixedtheta']:
        c=np.load(f'out/cl_{n}.npz'); r=R(c,a if a!='pp_limber' else 'pp_limber'); 
        if a=='pp_limber': r[:4]=R(c,'pp')[:4]
        print(('  '+n).ljust(26),' '.join('%+7.3f'%v for v in r), f" h={float(c['h']):.4f}" if 'h' in c else '')
z=G['zP']; kk=[1e-4,1e-3,3e-3,1e-2,3e-2,.1,.3,1.]; print('\nP_cb(k) / P_m(k) model/GR-1 [%] at z=0, k=',kk,' then P_cb at z=100')
for n in names:
    M=np.load(f'out/model_{n}.npz'); r=lambda q,i:' '.join('%+6.2f'%(100*np.interp(np.log(k),np.log(G['kP']),M[q][i]/G[q][i]-1)) for k in kk); print(('  '+n).ljust(18),r('P_cb',5),'|',r('P_m',5),'|',r('P_cb',0))
print('\nH(z)/H_GR-1 [%] at z='); zz=[1e5,3400,1100,264,30,10,5,3,2,1,.5]; print(' '*18,' '.join('%7g'%q for q in zz))
for n in names: M=np.load(f'out/model_{n}.npz'); print(('  '+n).ljust(18),' '.join('%+7.3f'%(100*(np.interp(-np.log1p(q),-np.log1p(M['bg_z']),np.log(M['bg_H']))-np.interp(-np.log1p(q),-np.log1p(M['bg_z']),np.log(G['bg_H'])))) for q in zz),' 100theta* %.5f r* %.3f'%(M['thstar'],M['rstar']))
print('\nphi+psi model/GR-1 [%], k x z'); zi=[ZT.tolist().index(q) for q in (3400,1100,264,30,1,0)]
for n in names+[]:
    M=np.load(f'out/model_{n}.npz'); w=lambda q:q['tr_phi']+q['tr_psi']; print(' ',n); [print('    k=%.0e '%KT[i],' '.join('%+7.3f'%(100*(w(M)[i,j]/w(G)[i,j]-1)) for j in zi)) for i in (0,3,5,6,8,11)]
print('\nGR vs class_ref (Newtonian gauge transfers) max |rel| over output z>=0 and a in class range'); 
for i,k in enumerate(KT):
    a=REF[f'pt{i}_a']; x=-np.log1p(ZT); ok=(x>np.log(a[0])+.5); f=lambda q:np.interp(x[ok],np.log(a),REF[f'pt{i}_{q}'])
    print('  k=%g'%k,' '.join('%s %.0e'%(m,np.abs(G['tr_'+m][i][ok]-f(q)).max()/np.abs(f(q)).max()) for m,q in (('phi','phi'),('psi','psi'),('tb','theta_b'),('tc','theta_cdm'))),'dc %.0e'%np.abs(G['tr_dc'][i][ok]/f('delta_cdm')-1).max())
