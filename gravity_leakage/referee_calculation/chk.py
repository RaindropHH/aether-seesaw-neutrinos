import sys,os; sys.path.insert(0,'../combined'); sys.dont_write_bytecode=True
import numpy as np
z=np.load('../combined/grid.npz'); d,m,C2=z['d'],z['m'],z['creq']; M=2.4e18; ok=(d>=2e-6)&(d<=.05)
for s in ('O4','k','c2','LV'):
    A=z['L_'+s]; L=A.min(-1); r=(L/A[...,4])**2; w=np.zeros_like(r,bool); w[:,ok]=True
    print(s,'(Lmax/k_sc)^2: max %.2f, fraction of grid >0.05: %.2f, >0.3: %.2f'%(r[w].max(),(r[w]>.05).mean(),(r[w]>.3).mean()))
    for dd,mm in ((.01,0),(.01,.1),(.05,.1),(.01,10),(.05,10)):
        j=np.argmin(abs(np.log(d/dd))); i=np.argmin(abs(m-mm)); print('   delta=%g mu=%g c2=%.1e Lmax=%.2e ksc=%.2e ratio^2=%.3f'%(dd,mm,C2[i,j],L[i,j],A[i,j,4],r[i,j]))
from lib import *
for sch in ('O4','k','c2'):
    for n,c2 in (('A',2.758e-4),('B',2.415e-3)):
        a,b,k=coef(sch,c2,2e-7); print(sch,n,'|v_mu-v_tau|=2e-31 (IceCube published c_tautau) at Lambda=%.2e'%lam_max(lambda L:abs(lowE(L,a,b)[0]),2e-31),' ; ratio at 1e11: %.1f'%(abs(lowE(1e11,a,b)[0])/2e-31))
print('ccrit(.01)',ccrit(.01),'ccrit(1e-6)',ccrit(1e-6),'aligned term / vacuum at 100 TeV:',.01*np.log(1e10/125)/(8*np.pi**2)*(1e5/246)**2)
