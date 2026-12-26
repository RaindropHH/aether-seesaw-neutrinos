from nb import *; from nb import _s; import time
# recombination response test: N_ur 3.044->3.3 in class_ref (HyRec) vs ratio of my effective 3-level atom
H3=_s(np.sort(REF['n33_bz']),REF['n33_H'][np.argsort(REF['n33_bz'])]); r=peebles(ZG,H3,TB0,.02237)/peebles(ZG,HREF,TB0,.02237); t=np.exp(_s(REF['n33_z'],np.log(REF['n33_xe']))(ZG)-XE0(ZG))
print('z, dlnx(CLASS), dlnx(mine), dlnH'); [print(z,'%.5f %.5f %.5f'%(np.interp(z,ZG[::-1],np.log(t)[::-1]),np.interp(z,ZG[::-1],np.log(r)[::-1]),np.log(H3(z)/HREF(z)))) for z in (1500,1300,1200,1100,1000,900,700,400,100)]
print('abs xe',[(z,round(float(np.interp(z,ZG[::-1],(peebles(ZG,HREF,TB0,.02237)/np.exp(XE0(ZG)))[::-1])),4)) for z in (1400,1100,900,300)])
G=Model(); t0=time.time(); c=cls(G); print('time',time.time()-t0); np.savez('out/cl_GR.npz',**c)
E=np.load('../setup/eftcamb_out/lcdm_eftflag0.npz')['unlensed']; T=2.7255e6; l=c['l']; f=l*(l+1)/2/np.pi*T*T
print('l  mine/CLASS-1: TT EE pp ; mine/CAMB-1: TT EE')
for i,L_ in enumerate(l):
    if L_ in (2,3,5,8,10,20,30,60,100,200,300,500,800,1000,1500,2000,2500): print(L_,*['%+.2e'%(c[a][i]/REF['cl_'+a][L_]-1) for a in ('tt','ee','pp')],*['%+.2e'%(f[i]*c[a][i]/E[L_,j]-1) for a,j in (('tt',0),('ee',1))], 'te %+.2e'%((c['te'][i]-REF['cl_te'][L_])/np.sqrt(c['tt'][i]*c['ee'][i])))
