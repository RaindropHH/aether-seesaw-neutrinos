"""Revision items 3-6: cut-off, flavour misalignment and bare counterterms, gravity power counting, supernova map, nu->3nu. Output: rev_loops.out, rev_sn.npz"""
import numpy as np, os
from core import *
H_=os.path.dirname(os.path.abspath(__file__)); out=open(H_+'/rev_loops.out','w'); rng=np.random.default_rng(7)
def pr(*a): print(*a); print(*a,file=out)
M=2.435e18; LAM=1e10; LN=np.log(LAM/125.); U=pmns(**{k:BEST[k] for k in ('s12','s13','s23','dcp')})
M2=(U*np.array([0,BEST['d21'],BEST['d31']]))@U.conj().T; v=V_HIGGS
pr('== 1. loop term with one consistent cut-off')
for L in (1e9,1e10,1e11,1e13,1.22e19):
    ln=np.log(L/125.); c=abs(M2[1,2])*ln/(16*np.pi**2*v**2); f=lambda d:v*np.sqrt(8*np.pi**2/(d*ln))/1e12
    pr(f'   Lambda={L:.2g} GeV: ln={ln:.1f} |c_mutau|/delta={c:.2e}  delta_max={2.7e-28/c:.3f} (90%), {3.9e-28/c:.3f} (99%)  E_LV(0.01)={f(.01):.2f} TeV  E_LV(0.05)={f(.05):.2f} TeV')
pr('== 2. what gravity allows (power counting, reduced Planck mass 2.435e18 GeV)')
for d,NS in ((1e-2,3),(5e-2,3)): pr(f'   delta={d}: S loop -> |Delta c13| ~ 2 delta N_S Lambda^2/(96 pi^2 M^2) < 1e-15 gives Lambda < {M*np.sqrt(1e-15*96*np.pi**2/(2*d*NS)):.1e} GeV ; at 1e10 GeV |Delta c13| = {2*d*NS*(LAM/M)**2/96/np.pi**2:.1e}')
for c2 in (3e-4,3e-3): pr(f'   c2={c2:g}: aether-graviton loop -> relative speed c2 Lambda^2/(16 pi^2 M^2) < 1e-20 gives Lambda < {M*np.sqrt(1e-20*16*np.pi**2/c2):.1e} GeV ; at 1e10 GeV {c2*(LAM/M)**2/16/np.pi**2:.1e}')
pr(f'   delta transmitted to matter at two loops, delta[Lambda^2/(16 pi^2 M^2)]^2 at 1e10 GeV: {1e-2*((LAM/M)**2/16/np.pi**2)**2:.1e}')
YT=1.777/174; 
for c2 in (3e-4,3e-3):
    f=lambda L:c2*(L/M)**2/16/np.pi**2*YT**2/(16*np.pi**2)*np.log(L/125.); a,b=1e5,1e13
    for _ in range(80): m=np.sqrt(a*b); a,b=(m,b) if f(m)<1e-29 else (a,m)
    pr(f'   c2={c2:g}: tau-Yukawa loop turns a Higgs/lepton speed mismatch c2 L^2/(16 pi^2 M^2) into c_tautau = {f(LAM):.1e} at 1e10 GeV; c_tautau < 1e-29 (section 3) needs Lambda < {a:.1e} GeV')
pr('== 3. flavour ratios at 100 TeV, source (1:2:0), averaged oscillations')
def frac(H,src=np.array([1,2,0])/3): w,Q=np.linalg.eigh(H); P=np.abs(Q)**2; return P@(P.T@src)
def ran(): q,r=np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))); return q*(np.diag(r)/abs(np.diag(r)))
E=1e14; d0=1e-2
for mu in (0.,.1):
    X2=M2-np.eye(3)*(BEST['d31']+mu); hs=X2/(2*E); al=d0*(-X2)*LN/(16*np.pi**2*v**2)
    f0=frac(hs-al*E); w,Q=np.linalg.eigh(-X2); rt=(Q*np.sqrt(np.maximum(w,0)))@Q.conj().T; dl=np.ptp(np.linalg.eigvalsh(al))
    pr(f'   mu0^2={mu:g}: aligned fractions {np.round(f0,4)}; E-term/mass-term at 100 TeV = {dl*E/(BEST["d31"]/2/E):.0f}; largest splitting of c_hat = {dl:.2e}')
    for x in (1e-4,1e-3,1e-2,1e-1,.3):
        s=[]
        for _ in range(300):
            D=np.diag(d0*np.array([1+x,1,1-x])); W=ran(); Rt=W@rt                     # m' = sqrt(D/2) W sqrt(-M^2): keeps M^2 exactly fixed
            mm=Rt.conj().T@D@Rt/2; s.append(np.abs(frac(hs-2*mm*LN/(16*np.pi**2*v**2)*E)-f0).max())
        pr(f'      delta_i spread x={x:g}: shift of a flavour fraction, median {np.median(s):.3f}, largest {np.max(s):.3f}')
for cb in (1e-32,1e-31,1e-30,1e-29,1e-28):
    X2=M2-np.eye(3)*BEST['d31']; hs=X2/(2*E); al=d0*(-X2)*LN/(16*np.pi**2*v**2); f0=frac(hs-al*E); s=[]
    for _ in range(300): A=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); A=A+A.conj().T; A*=cb/np.sqrt(np.sum(abs(A)**2)/3); s.append(np.abs(frac(hs-(al+A)*E)-f0).max())
    pr(f'   bare misaligned c_ab of size {cb:g} (A): shift median {np.median(s):.3f}, largest {np.max(s):.3f}')
pr('== 4. nu -> nu nu nubar on the light branch (delta>0), estimate rate ~ n_pocket sigma, sigma=G_F^2 s/pi, s=2Em\'')
for n,mp in (('A',3.5e-3),('B',2.26e-2)):
    for E_ in (1e15,1e19): pr(f'   {n}: E={E_:.0e} eV rate ~ {mp**3/np.pi**2*GF**2*2*E_*mp/np.pi:.1e} eV (Hubble 1.4e-33 eV)')
pr('== 5. supernova: where does V = delta p lie, and are nubar_e lost?  profiles read by eye from Fig. 1a (0.15 s) and 1b (6 s) of hep-ph/9702372')
prof={'0.15 s':(np.array([54,60,80,100,150,200,300,450.]),np.array([1.6e11,4e10,2.3e10,1e10,1.6e9,7e8,2.5e8,1e8]),np.array([54,70,80,100,120,150,160,200,300,420.]),np.array([.16,.17,.19,.26,.31,.327,.3333,.36,.43,.49])),
      '6 s':(np.array([10.8,11.3,11.8,12,12.5,13,15,20.]),np.array([1e13,3e12,1e11,1e10,5e8,2e8,3e7,8e6]),np.array([10.8,11.3,11.6,12,12.5,13,20.]),np.array([.02,.05,.13,.3333,.45,.46,.44]))}
K=VCC_UNIT; 
def surv(t,d,p,kind):
    """Landau-Zener survival of a nubar emitted at the neutrinosphere. kind 'e' or 'x'"""
    a,rho,b,ye=prof[t]; r=np.linspace(a[0],a[-1],20001); R=np.exp(np.interp(np.log(r),np.log(a),np.log(rho))); Y=np.interp(r,b,ye)
    V=K*R*((1-3*Y)/2 if kind=='e' else (1-Y)/2); s=np.sign(V-d*p); i=np.where(s[1:]*s[:-1]<0)[0]; P=1.; g=0
    m2=BEST['d31']; eff=np.array([m2,m2-BEST['d21'],0])@np.abs(U[0])**2 if kind=='e' else m2          # (m'^dag m')_ee = delta/2 x eff
    for k in i: sl=abs(V[k+1]-V[k])/((r[k+1]-r[k])*KM); g=np.pi*d*eff/sl; P*=np.exp(-g)
    return P,g
gr=np.logspace(-15,-7,161); sv={}; x=np.linspace(.25,14,56); wq=np.exp(-x)      # E^2 x number spectrum ~ x^3 e^{-x} weighting of detected events, <E>~15 MeV
for t in prof:
    for kd in ('e','x'):
        sv[(t,kd)]=np.array([np.sum(wq*x**4*np.array([surv(t,d,max(q,.05)*3.5e6,kd)[0] for q in x]))/np.sum(wq*x**4) for d in gr])
    l=gr[sv[(t,'e')]<.5]; m=gr[sv[(t,'e')]<.5]
    pr(f'   t={t}: event-weighted nubar_e survival < 50% for delta = {l.min():.1e} to {l.max():.1e}' if len(l) else f'   t={t}: nubar_e survival never below 50% (minimum {sv[(t,"e")].min():.2f})')
    l=gr[sv[(t,'x')]<.5]; pr(f'        nubar_mu,tau survival < 50% for delta = {l.min():.1e} to {l.max():.1e}')
    pr('        delta: '+' '.join(f'{d:.0e}' for d in gr[::20])); pr('        P(nubar_e): '+' '.join(f'{d:.2f}' for d in sv[(t,'e')][::20]))
for rho,Yn in ((3e14,.7),(1e12,.8),(1e11,.8)): V=K*rho*Yn/2; pr(f'   rho={rho:.0e} g/cc: |V_NC|={V:.2g} eV, crossing for 15 MeV at delta={V/1.5e7:.1e}')
np.savez(H_+'/rev_sn.npz',gr=gr,**{f'{t[0]}_{t[1]}'.replace(' ','').replace('.','p'):sv[t] for t in sv})
