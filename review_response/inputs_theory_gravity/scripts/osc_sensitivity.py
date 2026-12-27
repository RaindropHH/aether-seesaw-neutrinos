"""(1) one-loop running of rge.py against the published full running of Huang-Zhou 2009.04851 at 1e5,1e8,1e12 GeV;
(2) sensitivity of |c_mutau|/delta, delta_max and c_crit to the oscillation inputs (paper values, NuFIT 6.0 with and without SK, 2410.05380 Table 1) and to v;
(3) sign dependence of the flavour recast."""
import sys,os,numpy as np; sys.dont_write_bytecode=True
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0]=[W+'/scripts',W+'/rerun/HZ_2.4353e18/gl/calc_hidden',__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/code']
from sm_inputs import hz; import rge
from core import pmns,BEST
s=rge.couplings(1e13); print('(1) one-loop started from HZ at 173.1 GeV, ratio to HZ table: g1 g2 g3 yt yb ytau')
for mu in (1e5,1e8,1e12): print('   %.0e'%mu,' '.join('%.4f'%(a/b) for a,b in zip(s(np.log(mu/rge.MZ)),hz(mu))))
t=lambda a,b:np.trapezoid
print('(2)')
P={'paper':BEST,'NuFIT6 with SK':dict(s12=.308,s13=.02215,s23=.470,dcp=np.radians(212),d21=7.49e-5,d31=2.513e-3),'NuFIT6 no SK':dict(s12=.307,s13=.02195,s23=.561,dcp=np.radians(177),d21=7.49e-5,d31=2.534e-3)}
P['paper, NuFIT angles SK']={**P['NuFIT6 with SK'],'d21':BEST['d21'],'d31':BEST['d31'],'s12':BEST['s12']}
ln=np.log(1e10/125)
def m2(o): U=pmns(o['s12'],o['s13'],o['s23'],o['dcp']); return (U*np.array([0,o['d21'],o['d31']]))@U.conj().T
def frac(H): w,Q=np.linalg.eigh(H); p=np.abs(Q)**2; return p@(p.T@(np.array([1,2,0])/3))
def shift(o,d,c,sg,E=1e14):
    X=m2(o)-np.eye(3)*o['d31']; H0=(X/(2*E)+d*X*ln/(16*np.pi**2*174.1e9**2)*E)/o['d31']; f0=frac(H0)
    return np.abs(frac(H0-sg*c*E/o['d31']*np.diag([0,0,1.]))-f0).max()     # sg=+1: positive c_tautau in the IceCube convention, H=...-E c^(4) (nu_tau faster... lower energy)
def crit(o,d,sgs,sh):
    for c in np.geomspace(1e-32,1e-25,1401):
        if max(shift(o,d,c,s) for s in sgs)>=sh: return c
for n,o in P.items():
    for v in (174.0e9,174.10e9):
        A=np.abs(m2(o)[1,2])*ln/(16*np.pi**2*v*v)
        if v<174.05e9 or n=='paper': print('   %-24s v=%.2f |c_mutau|/delta %.3e  delta_max(2.7e-28) %.4f  (3.9e-28) %.4f'%(n,v/1e9,A,2.7e-28/A,3.9e-28/A))
print('(3) columns: shift at |c|=2e-31, delta=0, for c>0 , c<0 ; c_crit(delta=0.01) either sign, c>0 only, c<0 only (same calibration, either sign)')
for n,o in P.items():
    a,b=[shift(o,0,2e-31,s) for s in (1,-1)]; m=.9999*max(a,b)
    print('   %-24s %.3f %.3f | %.2e %.2e %.2e | calibrated on c>0 only: c<0 crit %.2e'%(n,a,b,*[crit(o,.01,q,m) for q in ((1,-1),(1,),(-1,))],crit(o,.01,(-1,),.9999*a)))
