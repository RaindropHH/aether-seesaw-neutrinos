"""Tree-level 2->2 amplitudes and s-wave (J=0) unitarity, flat metric, c13=0.  (a) khronon u=grad T/|grad T| with its own cubic/quartic vertices (../calc_physical/strong.py lag);
(b) general unit vector for any c1 (../calc_physical/strong3.py lag), with spin-0 (L) and spin-1 (T) external modes in the J=0 channels LL, TT(even), TT(odd).
Units: amplitude in k_L^2/M^2 * c2^.5 c14^-1.5 for LL. Partial wave a0=(1/32pi)(1/2)int dcos M/(v_i v_j)^{3/2}; |a0|<1/2."""
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/calc_physical')
import numpy as np, strong, strong3
from mpmath import mp,mpf,mpc,matrix
mp.dps=40; M=2.4e18; E3=[[1,0,0],[0,1,0],[0,0,1]]
def khronon_cm(cos,c14,c2): return float((strong.amp(mpf(1),mpf(cos),mpf(c14),mpf(c2))[0]*mp.power(c14,mpf(3)/2)/mp.sqrt(c2)).real)
def amp4(L,c1,c14,c2):       # L: 4 legs ([w,k],pol u_i), incoming momenta; returns amplitude for L2=(M^2/2)..., M=1
    lag=strong3.lag; V4=lag(L,c1,c14,c2)[15]; tot=V4
    for (a,b,c_,d_) in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        q=[L[a][0][m]+L[b][0][m] for m in range(4)]; mq=[-x for x in q]
        V=matrix([lag([L[a],L[b],(mq,x)],c1,c14,c2)[7] for x in E3]); U=matrix([lag([L[c_],L[d_],(q,x)],c1,c14,c2)[7] for x in E3])
        K=matrix(3,3)
        for i in range(3):
            for j in range(3): K[i,j]=lag([(mq,E3[i]),(q,E3[j])],c1,c14,c2)[3]
        tot-=(V.T*mp.inverse(K)*U)[0]
    return tot
def pair(kind,cos,k,w,sg):   # two back-to-back legs along n(theta); list of (weight, leg1, leg2)
    s=mp.sqrt(1-cos*cos); n=[s,mpf(0),cos]; e1=[cos,mpf(0),-s]; e2=[mpf(0),mpf(1),mpf(0)]; r=1/mp.sqrt(2)
    leg=lambda sgn,pol:([sg*w]+[sg*sgn*k*x for x in n],pol)
    if kind=='L': return [(mpf(1),leg(1,[1j*sg*x for x in n]),leg(-1,[-1j*sg*x for x in n]))]
    if kind=='T+': return [(r,leg(1,e1),leg(-1,e1)),(r,leg(1,e2),leg(-1,e2))]
    if kind=='T-': return [(r,leg(1,e1),leg(-1,e2)),(-r,leg(1,e2),leg(-1,e1))]
def M_ij(i,j,cos,c1,c14,c2):       # E=2 (total energy), so w=1; canonical fields (1/sqrt(c14) per leg)
    l,t=mp.sqrt(c2/c14),mp.sqrt(c1/c14); ki=1/(l if i=='L' else t); kj=1/(l if j=='L' else t); tot=0
    eps=mpf(10)**-12            # tiny offset keeps the s channel regular
    for a,x1,x2 in pair(i,mpf(1),ki,mpf(1),1):
        for b,y1,y2 in pair(j,mpf(cos),kj,mpf(1),-1): tot+=a*b*amp4([x1,x2,y1,y2],c1,c14,c2)
    return (tot/c14**2).real
X,W=np.polynomial.legendre.leggauss(10)
def a0(i,j,c1,c14,c2):       # coefficient of w^2/M^2 (w = energy of one quantum)
    c1,c14,c2=map(mpf,(c1,c14,c2)); v=lambda q:mp.sqrt((c2 if q=='L' else c1)/c14)
    return float(sum(mpf(w)*M_ij(i,j,mpf(x),c1,c14,c2) for x,w in zip(X,W))/2/(32*mp.pi)/(v(i)*v(j))**mpf(1.5))
def scales(c1,c14,c2):
    l,t=np.sqrt(c2/c14),np.sqrt(c1/c14); LL,LT,TT,OO=a0('L','L',c1,c14,c2),a0('L','T+',c1,c14,c2),a0('T+','T+',c1,c14,c2),a0('T-','T-',c1,c14,c2)
    k=lambda a,v:M*np.sqrt(.5/abs(a))/v; ev=np.abs(np.linalg.eigvalsh([[LL,LT],[LT,TT]])).max()
    u=M*c14**.75*c2**-.25
    return dict(kLL=k(LL,l)/u,kTT=k(TT,t)/u,kTTodd=k(OO,t)/u,kTTcoupled=k(ev,t)/u,kLLcoupled=k(ev,l)/u,a=(LL,LT,TT,OO))
if __name__=='__main__':
    print('== khronon against general vector with c1->oo: LL->LL amplitude, units k^2/M^2 c2^.5 c14^-1.5',flush=True)
    for c14,c2 in ((2e-7,2.803e-4),(2e-7,2.47e-3)):
        for co in (0.,.3,.7): print('  c14=%g c2=%g cos=%g: khronon %.6f ;'%(c14,c2,co,khronon_cm(co,c14,c2)),' '.join('c1=%g: %.6f'%(c1,float(M_ij('L','L',co,mpf(c1),mpf(c14),mpf(c2))*mpf(c2)/mpf(c14)*mp.power(c14,1.5)/mp.sqrt(c2)/mp.power(mpf(c2)/c14,1.5))) for c1 in (1e2,1e6)),flush=True)
        m=sum(w*khronon_cm(x,c14,c2) for x,w in zip(X,W))/2; kc=np.sqrt(16*np.pi/abs(m)); print('   khronon J=0: M0=%.4f -> k_sc=%.3f M c14^.75 c2^-.25 = %.3g GeV'%(m,kc,kc*M*c14**.75*c2**-.25),flush=True)
    print('== LL, J=0: M0(c1) is 4-b c2/c1 : fit of b',flush=True)
    for c2 in (2.803e-4,2.47e-3):
        for r in (.05,.142,.4,1.,3.,30.):
            m=-a0('L','L',r*c2,2e-7,c2)*32*np.pi*-1; m*=(c2/2e-7)*2e-7**1.5/c2**.5; print('  c2=%g c1/c2=%g: M0=%.4f  b=%.4f  k_sc=%.3f'%(c2,r,m,(4-m)*r,np.sqrt(16*np.pi/abs(m))),flush=True)
    print('== khronon, other frames (total momentum not zero; strong2.py run): amplitude, same units')
    import strong2
    for e in (.3,.6):
        for ph in ((.4,.3),(1.2,.8),(2.,2.2)): print('  k2=(%.1f,0,%.2f) k1, direction %s:'%(e,-1+e/3,ph),strong2.run([0,0,1],[mpf(e),0,-1+mpf(e)/3],ph,mpf('2e-7'),mpf('2.47e-3'))[4],flush=True)
    print('== general vector; wave numbers in units M c14^.75 c2^-.25 at which |a0|=1/2.  LL: only spin-0 quanta. TT: spin-1 quanta. coupled: largest eigenvalue, wave number of the T quanta')
    for nm,c2 in (('A',2.803e-4),('B',2.47e-3)):
        for c14 in (2e-7,3.2e-9):
            for c1 in ((c14*1.01,2.9e-5,1e-4,c2) if nm=='A' else (c14*1.01,3.5e-4,1e-3,c2)):
                s=scales(c1,c14,c2); u=M*c14**.75*c2**-.25; print('  %s c14=%.1e c1=%.2e c1/c2=%.3g | LL %.3f (v1 formula %.3f) | TT even %.3g odd %.3g | coupled %.3g | smallest %.2e GeV | a: '%(nm,c14,c1,c1/c2,s['kLL'],min(3.54,2.4*np.sqrt(c1/c2)),s['kTT'],s['kTTodd'],s['kTTcoupled'],u*min(s['kLL'],s['kTT'],s['kTTodd'],s['kTTcoupled'])),' '.join('%.4g'%x for x in s['a']),flush=True)
