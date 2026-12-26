"""Numbers derived in this folder (not quoted from papers).  Speeds in units of the reference speed.
Conventions: fermion c_mu nu = (4/3)c00 (u_mu u_nu - eta/4) => c_f = 1-(4/3)c00 ; photon c_gamma = 1-kappa_tr.
For a species with speed excess D = c_f - c_ref in the frame u:  c_JK = -D u_J u_K (J != K or traceless part)."""
import numpy as np
M=2.4e18; me,mmu,mtau,mp,mW,mt=0.511e-3,0.10566,1.777,0.938,80.4,172.5
print("== 1. photon decay thresholds: c_gamma-c_X < 2 mX^2/E^2")
for E,l in ((1.42e6,'1.42 PeV central'),(1.16e6,'1.42-2*0.13 PeV')):
    print(l,{n:f"{2*m*m/E**2:.2g}" for n,m in dict(e=me,mu=mmu,tau=mtau,W=mW,top=mt).items()})
print("check published (Crivellin et al.): 4/3*1.9e-19=%.2g, 4/3*8.3e-15=%.2g"%(4/3*1.9e-19,4/3*8.3e-15))
print("== 2. Cherenkov: c_X-c_gamma < m^2/(2E^2)")
print("mu 1 PeV %.2g (published 4/3*4.2e-15=%.2g)"%(mmu**2/2/1e12,4/3*4.2e-15))
print("Fe 212 EeV, 2 sigma low 25%%: E=%.3g -> %.2g (published 6e-20)"%(2.12e11*(1-.5),52**2/2/(2.12e11*.5)**2))
print("== 3. Gagnon-Moore c1-c1/2 bounds, scaling (A E)")
for A in (1,4,14,56):
    for E in (3e11,1e11):
        p=E/A; print("A=%d E=%.0e GeV: %.2g < c1-c1/2 < %.2g"%(A,E,-mp**2/.6/p**2,mp**2/.7/p**2))
fg,fe=.627+.159+.019,.077+.075+.002; Fg,Fe=.024+.046+.054+.065,.004+.008+.393+.439
print("gauge share: photon %.3f electron %.3f; d(c_gamma-c_e)/d(c1-c1/2) ~ %.3f"%(fg,fe,fg-fe))
print("from -3e-20<c_g-c_e<6e-21:  %.2g < c1-c1/2 < %.2g"%(-3e-20/(fg-fe),6e-21/(fg-fe)))
print("== 4. sidereal limits if the preferred frame = CMB frame")
b=1.2336e-3; ra,de=np.radians(167.94),np.radians(-6.94)
u=b*np.array([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]); print("u_XYZ/1e-3",u*1e3)
P={'YZ':u[1]*u[2],'XZ':u[0]*u[2],'XY':u[0]*u[1],'-':u[0]**2-u[1]**2}
def fit(name,rows,scale=1):
    a=np.array([r[0] for r in rows]);m=np.array([r[1] for r in rows]);s=np.array([r[2] for r in rows])
    w=1/s**2; D=(w*a*m).sum()/(w*a*a).sum(); e=(w*a*a).sum()**-.5
    chi=(((m-a*D)/s)**2).sum()
    print("%s: %.2g +- %.2g (1s), chi2/dof=%.1f/%d, 95%%: [%.2g, %.2g]"%(name,D,e,chi,len(rows)-1,D-1.96*e,D+1.96*e)); return D,e
# Dreissen et al 2206.00570: electron c_JK (single component, symmetric), relative to photon
fit("c_e-c_gamma, Yb+",[(-P['-'],-5.2e-21,7.8e-21),(-P['XY'],4.4e-21,3.9e-21),(-P['XZ'],-5e-21,9.3e-21),(-P['YZ'],6.3e-21,8.9e-21)])
# Smiciklas et al 1106.0738: neutron only, sums c_JK+c_KJ
fit("c_n-c_ref, Ne-Rb-K, neutron only",[(-2*P['YZ'],4.8e-29,4.4e-29),(-2*P['XZ'],-2.8e-29,3.4e-29),(-2*P['XY'],-1.2e-29,1.4e-29),(-P['-'],1.4e-29,1.7e-29)])
# Flambaum-Romalis 1610.08188 Eq.(12): c_n+0.9c_p-0.4 kDE, kDE_JK = -2 kappa_tr u_J u_K = 2 D_gamma u u
S=fit("S=D_n+0.9D_p+0.8D_gamma (relative to strong sector)",[(-2*P['YZ'],-5.3e-29,4.9e-29),(-2*P['XZ'],3.1e-29,3.8e-29),(-2*P['XY'],1.3e-29,1.6e-29),(-P['-'],-1.6e-29,1.9e-29)])
print("-> if all hadronic speeds equal: c_gamma-c_had = S/0.8 : [%.2g,%.2g]"%((S[0]-1.96*S[1])/.8,(S[0]+1.96*S[1])/.8))
fit("c_p-c_ref, Cs fountain 1612.07390",[(-2*P['YZ']*mp,2.0e-24,7.0e-24),(-2*P['XZ']*mp,-1.1e-24,2.2e-24),(-2*P['XY']*mp,-1.3e-24,5.2e-24),(-P['-']*mp,-.2e-23,1.2e-23)])
sin2=np.cos(de)**2; Y22=.25*np.sqrt(15/2/np.pi)*sin2
print("LIGO |c(I)22|<1.8e-22 -> |c_gamma-c_e| < %.2g"%(1.8e-22/(b*b*8*np.pi/15*Y22)))
print("== 5. c13 from -3e-15<cT-1<7e-16, cT^2=1/(1-c13): %.2g < c13 < %.2g"%(1-(1-3e-15)**-2 if 0 else -6e-15,1.4e-15))
print("   gravitational Cherenkov c-cg<2e-15 -> c13>-4e-15 ; <2e-19 -> c13>-4e-19")
print("== 6. c14: |alpha1|=4c14, |alpha2|->c14/2 (c2>>c14, c13=0)")
def al2(c14,c2): return c14*(c14+2*c2*c14-c2)/(c2*(2-c14))
for n,c2 in (('A',2.8e-4),('B',2.4e-3)):
    print(n,"alpha2/c14 at c14=2e-7: %.4f"%(al2(2e-7,c2)/2e-7),"; c14 max for |a2|<2.4e-7: %.2g, 1.6e-9: %.2g"%(4.8e-7,3.2e-9))
print("   alpha1 joint -1.6e-5 -> c14<%.1g"%(1.6e-5/4))
print("== 7. c2 = lambda-1 (c13=0): 95%% limits 10^-3.2=%.2g, 10^-3.1=%.2g, 10^-2.8=%.2g"%(10**-3.2,10**-3.1,10**-2.8))
for n,c2 in (('A',2.8e-4),('B',2.4e-3),('paper value',3e-3)): print("  ",n,c2,"GN/Gc-1 = %.2g"%(1.5*c2))
print("== 8. spin-0 strong coupling (Blas-Pujolas-Sibiryakov Eqs 5.14-5.15, khronometric): Lp=Ma^1.5 Ml^-0.5, Lw=(Ma Ml)^0.5")
for n,c2 in (('A',2.8e-4),('B',2.4e-3)):
    for c14 in (2e-7,3e-9):
        a,l=np.sqrt(c14)*M,np.sqrt(c2)*M; print("  ",n,"c14=%.0e: Lp=%.2g GeV, Lw=%.2g GeV"%(c14,a**1.5/l**.5,(a*l)**.5))
print("== 9. Paper estimate c2 L^2/(16 pi^2 M^2)")
for L in (1e9,1e10,1e11,1e13): print("  L=%.0e"%L,["%.2g"%(c2*L*L/16/np.pi**2/M**2) for c2 in (2.8e-4,2.4e-3)])
for lim in (1e-20,6e-21,3e-20,1.5e-23): print("  Lambda for limit %.2g:"%lim,["%.2g"%(4*np.pi*M*(lim/c2)**.5) for c2 in (2.8e-4,2.4e-3)])
print("== 10. Lab anisotropy as a limit on c1-c1/2 (photon gauge share .805, proton ~.50; indicative)")
lo,hi=(S[0]-1.96*S[1])/.8/.305,(S[0]+1.96*S[1])/.8/.305; print("  %.2g < c1-c1/2 < %.2g"%(lo,hi))
print("== 11. Lambda scales for charge-blind limits, c2 L^2/(16pi^2M^2)=limit")
for lim in (9e-21,4.6e-20,1e-22): print("  %.2g:"%lim,["%.2g"%(4*np.pi*M*(lim/c2)**.5) for c2 in (2.8e-4,2.4e-3)])
