import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import numpy as np,json
O=CROOT+'/setup/eftcamb_out/'; g=lambda n:np.load(O+n+'.npz')
L=g('lcdm_eftflag0'); l=np.arange(2801); sel=lambda a,b:(l>=a)&(l<=b)
def cmpr(A,B,tag):
    a,b=A['lensed'][:2801],B['lensed'][:2801]; r=a[2:,0]/b[2:,0]-1; e=a[2:,1]/b[2:,1]-1; p=A['lens_potential'][2:2000,0]/B['lens_potential'][2:2000,0]-1; pk=A['pk'][0]/B['pk'][0]-1; pk=A['pk'][-1 if A['pkz'][-1]<A['pkz'][0] else 0]/B['pk'][-1 if B['pkz'][-1]<B['pkz'][0] else 0]-1
    ll=l[2:]; print(tag,'TT l=2,10,30,220,1000,2000:',np.round([r[ll==x][0] for x in(2,10,30,220,1000,2000)],5),'EE 10,100,1000:',np.round([e[ll==x][0] for x in(10,100,1000)],5),'pp 10,100,1000:',np.round([p[x-2] for x in(10,100,1000)],5),'Pk(z=0) k=.001,.01,.1,1:',np.round(np.interp([1e-3,.01,.1,1],A['k_h'],pk),5))
for c in('1.0e-03','2.4e-03','1.0e-02'):
    R=g(f'horava_c2_{c}_c14_2e-07'); cmpr(R,L,f'c2={c} vs LCDM'); print('   H/H_lcdm(z=0,1,10,1000)',(R['H_z']/L['H_z'])[[0,3,6,8]],'expected early',(1-1e-7)**.5/(1+1.5*float(c))**.5)
    for e in('1e-04','1e-05','1e-06'): cmpr(g(f'horava_c2_{c}_c14_{e}'),R,f'   c14={e} vs 2e-7')
