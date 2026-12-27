"""Relation c_tautau <-> Lambda. (1) paper's running (gravity_leakage/final/common.py), (2) own leading-log check: tau Yukawa loop with
running Higgs/lepton speed difference, coefficient 2/3 from the Feynman-parameter integral int 2x(1-x)=1/3 times 2 ln."""
import sys; sys.dont_write_bytecode=True
sys.path.insert(0,__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/gravity_leakage/final')
import numpy as np
from common import coef2,lowE,X0,top,crit
C2={'A':2.80e-4,'B':2.47e-3}
CASE=(('i','sym',None),('ii','k',None),('iii','eta',None),('iii eta=delta','eta',.01),('iv','full',None))
def cpred(b,case,L,xi=0.):
    n,s,e=[q for q in CASE if q[0]==case][0]; a,k,_=coef2(s,C2[b],2e-7,xi,eta=e); return lowE(L,a,k)[0]        # v_numu-v_nutau = c_tautau-c_mumu
def Lmax(b,case,c,xi=0.): return top(lambda L:abs(cpred(b,case,L,xi)),c)
if __name__=='__main__':
    print('own quadrature of 2 int x(1-x) dx =',2*sum((i+.5)/1000*(1-(i+.5)/1000) for i in range(1000))/1000,'-> dv_L = (2/3) y^2 ln/(16pi^2) (v_H-v_e)')
    for b in C2:
        for q in CASE:
            c=cpred(b,q[0],1e10); a,k,_=coef2(q[1],C2[b],2e-7,eta=q[2]); print(b,'%-14s'%q[0],'c_tautau(1e10 GeV)=%+.2e'%c,'plain leading log without running of the inputs %+.1e'%(-2/3*1.0e-4*np.log(1e10/125)/(16*np.pi**2)*k*X0(1e10)),' L(1.54e-28)=%.2e L(2e-31)=%.2e'%(Lmax(b,q[0],1.54e-28),Lmax(b,q[0],2e-31)),' local exponent dln c/dln L=%.2f'%(np.log(cpred(b,q[0],3e10)/c)/np.log(3)))
        print('  sign for xi=1/6, 1 in case iii:',['%+.1e'%cpred(b,'iii',1e10,x) for x in(1/6,1.)])
