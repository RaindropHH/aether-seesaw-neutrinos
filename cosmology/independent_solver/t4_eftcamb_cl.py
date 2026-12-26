from nb import *; import sys
out={}
def rep(n,c,ref,j=None):
    f=c['l']*(c['l']+1)/2/np.pi*(2.7255e6)**2
    return c
l=LL; sel=[i for i,q in enumerate(l) if q in (2,5,10,20,30,60,100,220,200,500,1000,1500,2000,2500)]
g=cls(Model()); np.savez('out/cl_GR.npz',**g); print('LCDM vs CLASS: l tt ee pp pp_limber')
for i in sel: print(l[i],*['%+.1e'%(g[a][i]/REF['cl_'+a[:2]][l[i]]-1) for a in ('tt','ee','pp','pp_limber')],'te %+.1e'%((g['te'][i]-REF['cl_te'][l[i]])/np.sqrt(g['tt'][i]*g['ee'][i])))
P0=np.load('out/eftcamb/c2_0_c14_0_ton_0_acc1.npz')
for c2 in (1e-3,2.4e-3,1e-2):
    M=Model('c2',c2=c2); c=cls(M); np.savez(f'out/cl_c2only_{c2:g}.npz',**c); E=np.load(f'out/eftcamb/c2_{c2:g}_c14_1e-05_ton_1e-08_acc1.npz'); print('c2',c2,'model/LCDM-1 [%]: l | TT mine EFTCAMB | EE | pp(mine LOS, Limber, EFTCAMB)  zre',c['zre'])
    for i in sel:
        L_=l[i]; r=lambda a:100*(c[a][i]/g[a][i]-1); e=lambda n,j:100*(E[n][L_,j]/P0[n][L_,j]-1)
        print(f"{L_:5d} | {r('tt'):+.3f} {e('unlensed',0):+.3f} | {r('ee'):+.3f} {e('unlensed',1):+.3f} | {r('pp'):+.3f} {r('pp_limber'):+.3f} {e('lens_potential',0):+.3f}")
    G=Model(); x=-np.log1p(np.array([100.,10,1,0])); print('   P(k) ratio-1 [%] at z=100,10,1,0: k(1/Mpc), mine, EFTCAMB')
    for k in (3e-4,1e-3,3e-3,1e-2,3e-2,.1,.3,1.):
        w=lambda M_:gi(M_.run(k,x,rtol=1e-7,atol=1e-9),k,M_,x)['Dcb_cdm']; a=100*((w(M)/w(G))**2-1); e=[100*(np.exp(np.interp(np.log(k/.6736),np.log(E['k_h']),np.log(E['pk'][j]/P0['pk'][j])))-1) for j in (3,2,1,0)]; print('   %.0e'%k,' '.join('%+.3f'%v for v in a),'|',' '.join('%+.3f'%v for v in e))
