"""Is the heavy-speed state S empty and does f0(q) stay massless Fermi-Dirac?  B: m'=22.6 meV, delta=.01 (natural units, GeV)"""
import numpy as np
GF=1.1664e-5; MP=1.2209e19; mW,mZ=80.4,91.2; d=.01; gs=lambda T:np.interp(np.log(T),np.log([1e-4,5e-4,2e-3,.1,.15,.2,.5,2,10,100,1e4]),[3.4,8,10.7,14,20,55,65,75,86,100,106.75])
H=lambda T:1.66*np.sqrt(gs(T))*T*T/MP
for n,m in (('B',22.6e-12),('A',3.54e-12)):
    T=np.geomspace(1e-3,100,4000); p=3.15*T; G=1.27*GF**2*p*T**4       # nu_e collision rate, largest
    V=8*np.sqrt(2)*GF*p/3*(7*np.pi**2/120*T**4/mZ**2+7*np.pi**2/60*T**4/mW**2)     # thermal potential lowers E_nu: ADDS to the splitting delta p (delta>0): no resonance
    th2=(m/(d*p))**2; th2V=(m/(d*p+V))**2; D2=(m**2)/((d*p+V)**2+m**2+(G/2)**2)
    I=lambda t:np.trapezoid(G*t/H(T),np.log(T)); print(n,"S produced per nu by collisions+mixing, 1 MeV..100 GeV: vacuum mixing %.1e, with thermal potential and damping %.1e;"%(I(th2),I(D2)),' projection onto E_+ at decoupling (2 MeV): %.1e'%((m/(d*3.15*2e-3))**2))
    y=m/174.; T=100.; print('   portal y=%.1e; y^2 T/(8 pi H) at 100 GeV (Higgs phase, decays/inverse decays): %.1e'%(y,y*y*T/(8*np.pi)/H(T)))
    z=1100; Hz=1.44e-42*np.sqrt(.315*(1+z)**3+9e-5*(1+z)**4); print("   adiabaticity along E_-: H(z=1100)/2m' = %.0e; at decoupling H/(delta p) = %.0e"%(Hz/(2*m),H(2e-3)/(d*6.3e-3)))
    print("   gravitational Cherenkov (v-1<=delta/2) rate/H, order G p^3 delta^2/H at z=0: %.0e"%((1.7e-13*3.15)**3*d*d/MP**2/1.44e-42), '; weak scattering of relics G_F^2 T^5/H0: %.0e'%(GF**2*(1.7e-13)**5/1.44e-42))
r=(4/11)**(1/3)*1.00365*2.7255*8.617333e-5; print('T_nu0 = %.6e eV'%r)
# exact f0: spectral distortion. N_eff=3.044 by temperature rescaling vs same energy with undistorted T and extra high-p particles
print('number density if N_eff=3.044 is a pure temperature shift: n/n(T_inst) = %.4f;  physical decoupling (standard CLASS convention T/T_g=.71611): %.4f -> error of the -m\'n term %.1e'%(1.00365**3,(.71611/(4/11)**(1/3))**3,(.71611/(4/11)**(1/3)/1.00365)**3-1))
dn=(10.75/106.75); print('IF S had been in equilibrium above the weak scale (unknown UV physics; excluded by assumption only): n_S/n_nu=%.2f, Delta N_eff=%.2f for 3 species, and +m\' per S cancels %.0f%% of the shift'%(dn,3*dn**(4/3),100*dn))
