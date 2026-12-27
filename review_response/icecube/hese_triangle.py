"""Validation 1: flavour triangle of HESE-7.5 with an energy-independent composition"""
from hese_like import *
from multiprocessing import Pool
import time
def f(a): return profile(const(*a),full=True)+(lnZ(const(*a)),)
import sys
import hese_like as h
if len(sys.argv)>1: h.KDE=False
if __name__=='__main__':
    print('double-cascade term:','published event densities' if h.KDE else 'binned, public release')
    t=time.time(); r=f((1/3,1/3,1/3)); print('1:1:1  lnL=%.3f lnZ=%.3f'%(r[0],r[2]),'norm %.2f index %.2f conv %.2f prompt %.2f muon %.2f'%tuple(r[1]),'(published 1:1:1 fit, arXiv:2011.03545: norm 6.37, index 2.87)  %.1fs'%(time.time()-t))
    n=25; g=[(i/n,j/n,1-(i+j)/n) for i in range(n+1) for j in range(n+1-i)]
    with Pool(6) as p: R=p.map(f,g)
    L=np.array([q[0] for q in R]); Z=np.array([q[2] for q in R]); g=np.array(g); b=L.argmax(); print('best composition',g[b],'(published 0.20:0.39:0.42)','flux',np.round(R[b][1],2)); np.savez(H+'/hese_triangle%s.npz'%('' if h.KDE else '_binned'),g=g,L=L,Z=Z)
    T=2*(L.max()-L)
    for a in ((.35,.65,0),(.5,.5,0),(.65,.35,0),(1/3,2/3,0),(0,.4,.6),(0,.6,.4)): q=f(a); print('  %s TS=%.2f  ln(evidence/evidence(1:1:1))=%.2f'%(np.round(a,2),2*(L.max()-q[0]),q[2]-r[2]))
    e=g[:,2]<1e-9; print('smallest TS on the edge f_tau=0: %.2f at'%T[e].min(),g[e][T[e].argmin()],'(published, arXiv:2011.03561: f_tau=0 has TS=6.5, 2.8 sigma one-sided)')
    e=g[:,0]<1e-9; print('smallest TS on the edge f_e=0: %.2f'%T[e].min())
