"""Independent checks of the negative-energy claims. eV units. Own formulas, nothing imported from the checked scripts."""
import numpy as np, sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
kB=8.617333262e-5; Tn=(4/11)**(1/3)*(3.044/3)**.25*2.7255*kB; d=.01
Mr=2.435323e27; h100=2.1331961e-33; GF2=(1.1663788e-23)**2; t0=13.8e9*3.15576e7/6.582119569e-16
dm21,dm31=7.388e-5,2.509e-3
mp={'B':np.sqrt(d/2*(.1+dm31-np.array([0,dm21,dm31]))),'A':np.sqrt(d/2*(dm31-np.array([0,dm21,dm31])))}
x,wt=np.polynomial.laguerre.laggauss(90); f0=1/(np.exp(x)+1); W=wt*np.exp(x)*x**2*f0
def en(p,m): R=np.sqrt((d*p/2)**2+m*m); return (1+d/2)*p-R, 1+d/2-d*d*p/4/R     # E, dE/dp
def rho_P(z,ms):
    T=Tn*(1+z); r=P=0
    for m in ms: E,v=en(x*T,m); r+=T**3/np.pi**2*np.sum(W*E); P+=T**3/np.pi**2*np.sum(W*x*T*v)/3
    return r,P
print('T_nu=%.5e eV; one massless species rho today %.4e eV^4'%(Tn,7/8*np.pi**2/15*Tn**4))
for n,ob,h in(('B',.1404,.6879),('A',.1405,.6847)):
    ms=mp[n]; f=lambda z:rho_P(z,ms)[0]; g=lambda z:sum(rho_P(z,ms)); z1=brentq(f,.5,200); z2=brentq(g,.5,200)
    rc=3*Mr**2*h100**2; rg=np.pi**2/15*(2.7255*kB)**4
    zz=np.r_[-.999,-.9,np.linspace(-.5,60,3000),np.geomspace(60,1e6,300)]; a=[]; b=[]
    r0=rho_P(0,ms)[0]; g2=1+1.5*(2.47e-3 if n=='B' else 2.8e-4); L=g2*h*h*rc-ob*rc-rg-r0
    for z in zz: r,P=rho_P(z,ms); mm=ob*rc*(1+z)**3; gg=rg*(1+z)**4; a.append((r+P)/(mm+4/3*gg)); b.append(r/(mm+gg+L))
    print('%s: rho_nu=0 z=%.2f, rho+P=0 z=%.2f; min (rho+P)_nu/(rho+P)_rest %.5f, min rho_nu/rho_rest %.5f; today %.5f'%(n,z1,z2,min(a),min(b),a[np.argmin(abs(zz))]))
    m=ms[0]; pF=m/np.sqrt(1+d); occ=quad(lambda q:q*q/(np.exp(q/Tn)+1),0,min(pF,50*Tn))[0]*3/pF**3; print('   pocket occupation by relics today %.2e'%occ)
    pk=sum(quad(lambda p:p*p*en(p,q)[0],0,q/np.sqrt(1+d))[0]/np.pi**2 for q in ms if q>0); print("   filled pocket, all channels %.3e eV^4; -sum m'^4/12pi^2 = %.3e"%(pk,-sum(ms**4)/12/np.pi**2))
    print("   weak filling G_F^2 m'^9 t0 = %.2e eV^4 (m'^10: %.2e)"%(GF2*m**9*t0,GF2*m**10*t0))
    # filled at 160 GeV: modes p<m' then (upper bound), redshift by entropy
    s=(3.909/106.75)**(1/3)*2.7255*kB/160e9; pt=m*s; print('   pocket filled at 160 GeV: 3 channels / 3 relic flavours today = %.1e'%((pt**3/3/np.pi**2)/(1.5*1.2020569/np.pi**2*Tn**3)))
    # E- -> E+ : amplitude <= 2 max thetadot/(2R), H from radiation+matter
    for qT in(.001,.01,3.15):
        aa=np.geomspace(1e-9,1,20000); p=qT*Tn/aa; H=np.sqrt((ob*rc/aa**3+1.6918*rg/aa**4)/3)/Mr; R=np.hypot(d*p/2,m); gg=H*m*d*p/8/R**3
        print("   q/T=%g: largest thetadot/2R=%.1e -> P<%.1e ; H/m' at p=p_F %.1e"%(qT,gg.max(),4*gg.max()**2,np.interp(-pF,-p,H)/m))
    for lab,k in(('k=1/kpc',6.394e-27),('lambda=1 kpc',2*np.pi*6.394e-27),('lambda=1 Mpc',2*np.pi*6.394e-30)):
        for u in(1e-2,3e-3): print("   pairs by inhomogeneity %-13s u=%g: 2pi V^2/(2 p_F v H0): V=uk %.1e ; V=u k delta/4 %.1e"%(lab,u,*[2*np.pi*(u*k*c)**2/(2*pF*1.005*h100*h) for c in(1,d/4)]))
print('\nneutrality of the crossing: two-level problem, own integration of i psi\'=H psi with H=[[p,m],[m,(1+d)p]], p=K0/t^.5 ; phase of the trace removed')
def run(K,Xi=60,Xf=.02):   # radiation: X=(d p/2m)=t^-1/2 , m/H=K at X=1 -> H=1/2t, t in units with m=1: H(1)=1/K -> t1=K/2
    t1=K/2; X=lambda t:(t/t1)**-.5; h=lambda t:np.array([[-X(t),1],[1,X(t)]],complex)
    ti,tf=t1/Xi**2,t1/Xf**2; v=np.linalg.eigh(h(ti))[1][:,0]; s=solve_ivp(lambda t,y:-1j*(h(t)@y),(ti,tf),v.astype(complex),method='DOP853',rtol=1e-11,atol=1e-13); u=np.linalg.eigh(h(tf))[1][:,1]; return abs(u.conj()@s.y[:,-1])**2
for K in(1,4,10): print('  K=%g P(E+)=%.3e ; (1/16K^2)=%.3e'%(K,run(K),1/16/K**2))
print('\nlimits p->0 of every combination in Eqs (W0),(hier),(S),(vec),(Newtonian): D=-q/(1+e^-q) in units of T')
q,m,a,dd=sp.symbols('q m a delta',positive=True); R=sp.sqrt((dd*q/2)**2+(a*m)**2); s=(a*m)**2/(R+dd*q/2); eps=q-s; v=1+dd*s/2/R; w=s**2*(1+dd/2)/R/q; Dq=-q/2
for n_,e in(('D w',Dq*w),('q^2 D eps w',q**2*Dq*eps*w),('q^3 w',q**3*w),('q^3 D w^2/v',q**3*Dq*w**2/v),('D eps/q',Dq*eps/q),('w^2 D (no q^3)',Dq*w**2)): print('  %-16s ->'%n_,sp.simplify(sp.limit(e,q,0)))
print('  identity w-(1-v eps/q):',sp.simplify(sp.expand(sp.simplify(w-(1-v*eps/q)))), '| numeric', [float((w-(1-v*eps/q)).subs({q:y,m:1,a:2,dd:.01})) for y in(.3,2,9)])
