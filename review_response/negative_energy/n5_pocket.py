"""Vacuum bookkeeping, occupation of the pocket, filling estimates, electroweak turn-on, inhomogeneous mixing. natural units eV unless stated."""
import numpy as np; from scipy.integrate import quad; from scipy.interpolate import interp1d
K=8.617333262e-5; T0=1.6825076e-4; d=.01; H0=.6736*2.1332e-33; GF=1.1663788e-23; MP=1.220890e28; Mr=2.435323e27; t0=13.8e9*3.15576e7/6.582119569e-16; rL=.6847*3*Mr**2*H0**2
ms={'B':np.sqrt(d/2*(.1+2.509e-3-np.array([0,7.388e-5,2.509e-3]))),'A':np.sqrt(d/2*(2.509e-3-np.array([0,7.388e-5])))}
E=lambda p,m:(1+d/2)*p-np.sqrt((d*p/2)**2+m*m)
print('1. PRESSURE OF THE FILLED POCKET. rho_dark energy=%.3g eV^4, t0=%.3g/eV'%(rL,t0))
for n in ms:
    tot=0
    for m in ms[n][:1]:
        pF=m/np.sqrt(1+d); r=quad(lambda p:p*p*E(p,m),0,pF)[0]/np.pi**2; P=quad(lambda p:p**3*(1+d/2-d*d*p/4/np.sqrt((d*p/2)**2+m*m)),0,pF)[0]/3/np.pi**2
    tot=sum(quad(lambda p:p*p*E(p,m),0,m/np.sqrt(1+d))[0]/np.pi**2 for m in ms[n])
    print("   %s: filled pocket, one channel (2 helicities) rho=%.5e, P=%.5e eV^4, (rho+P)/|rho|=%.0e; -m'^4/12pi^2=%.5e; sum over channels %.3e = %.3g x dark energy"%(n,r,P,(r+P)/abs(r),-m**4/12/np.pi**2,tot,tot/rL))
print('   in general rho+P=int d^3p(E+p E\'/3) up to p_F = [p^3E/3]/pi^2 = 0 because E(p_F)=0. With a cut at another momentum it is not zero:')
m=ms['B'][0]; pc=.7*m; r=quad(lambda p:p*p*E(p,m),0,pc)[0]/np.pi**2; P=quad(lambda p:p**3*(1+d/2),0,pc)[0]/3/np.pi**2; print('   cut at 0.7 m\': rho+P=%.2e rho_abs %.2e'%(r+P,abs(r)))
print('2. OCCUPATION OF THE POCKET BY THE RELICS, B and A, heaviest channel: n(p<p_F)/capacity, capacity=2 p_F^3/(6 pi^2)')
fd=lambda x:1/(np.exp(x)+1)
for n in ms:
    m=ms[n][0]; pF=m/np.sqrt(1+d); s=''
    for z in(1e4,1100,100,41,10,3,0): T=T0*(1+z); y=pF/T; occ=3*quad(lambda x:x*x*fd(x),0,min(y,60))[0]/y**3; bl=3*quad(lambda x:x*x*(1-fd(x)),0,min(y,60))[0]/y**3 if y<60 else 1-occ; s+=' z=%g: %.2e'%(z,occ)
    print('   %s: p_F/T_nu today=%.1f;'%(n,pF/T0),s)
    cur=3*quad(lambda x:x*x*fd(x),0,40)[0]*(T0/pF)**3; print('      Pauli blocking of a filling process today: fraction of blocked final states %.1e'%cur)
print('3. FILLING RATE ESTIMATES (no phase-space factors), energy density after t0 [eV^4], heaviest channel')
for n in ms:
    m=ms[n][0]; print("   %s: weak G_F^2 m'^9 t0=%.1e (the paper writes m'^10, which has dimension eV^5: number %.1e); graviton (m'/M)^2 m'^5 t0=%.1e; aether F=sqrt(c14)M: c14=2e-7 %.1e, c14=4e-13 %.1e ; dark energy/10=%.1e"%(n,GF**2*m**9*t0,GF**2*m**10*t0,(m/Mr)**2*m**5*t0,m**7*t0/Mr**2/2e-7,m**7*t0/Mr**2/4e-13,rL/10))
    nr=.1827*T0**3; print("      relics as extra targets, n_nu G_F^2 m'^5 x m' t0=%.1e; F for 10%% of dark energy: %.1e GeV"%(nr*GF**2*m**6*t0,1e-9*np.sqrt(3*m**7*t0/(rL/10))))
print('   khronon speed sqrt(c2/c14): c2=2.47e-3,c14=2e-7: %.0f; A 2.8e-4: %.0f, against v<=1+d/2 -> no Cherenkov emission of khronons by the relics'%(np.sqrt(2.47e-3/2e-7),np.sqrt(2.8e-4/2e-7)))
print('4. ELECTROWEAK TURN-ON. v(T): 246 GeV sqrt(1-(T/Tc)^2), Tc=159.5 GeV; H=1.66 sqrt(106.75)T^2/M_Pl')
TE=159.5e9; H=lambda T:1.66*np.sqrt(np.interp(T,[1e6,1.5e8,2e8,1e9,1e10,1e11,1.6e11],[10.75,17,60,75,86,100,106.75]))*T*T/MP
print('   H(160 GeV)=%.2e eV, 1/H=%.1e s'%(H(TE),6.58e-16/H(TE)))
nm={}
for n in ms:
    m=ms[n][0]; e=np.geomspace(1e-6,.9,4000); mt=m*np.sqrt(1-(1-e)**2)
    tt=(1-(1-e))/H(TE)*1.; i=np.argmin(abs(mt*tt-1)); print("   %s: final m'/H(Tc)=%.0f. v(T) grows on the time (1-T/Tc)/(H) ; m'(t) t=1 at 1-T/Tc=%.1e, m'(T)/m'=%.2f there. Free-field modes with d p<~1/t=%.1e eV are not adiabatic: q/T=p/T<%.0e, share of the relics %.0e"%(n,m/H(TE),e[i],mt[i]/m,1/tt[i],1/tt[i]/d/TE,(1/tt[i]/d/TE)**3/6/1.803))
    # pocket: upper bound
    aE=T0/(TE*(3.909/106.75)**(1/3)*(1/1.00365)*(11/4)**(1/3)/(11/4)**(1/3)) # a at Tc from entropy: T_gamma0/T (g_s0/g_s)^(1/3)
    aE=2.7255*K/TE*(3.909/106.75)**(1/3); p_today=m*aE; nmax=3*2*p_today**3/(6*np.pi**2); print("      pocket then: p<m'=%.4f eV, at most 3 m'^3/(3 pi^2)=%.1e eV^3; today p<%.1e eV=%.1e T_nu, n<=%.1e eV^3=%.1e cm^-3, m' n=%.1e eV^4; relative to the relics n_nu: %.0e"%(m,m**3/np.pi**2,p_today,p_today/T0,nmax,nmax*(1/1.973269804e-5)**3,m*nmax,nmax/(3*.1827*T0**3)))
print('   thermal one-loop potential of an on-shell neutrino, W and Z loops, massive bosons (Feynman gauge): V=dE(p,T)')
g2,gp2=.42,.128
def V(k,T):  # GeV
    vv=246*np.sqrt(max(0,1-(T/159.5)**2)); r=0
    for C,M in((g2/2,np.sqrt(g2)/2*vv),((g2+gp2)/4,np.sqrt(g2+gp2)/2*vv)):
        G=lambda x:2*x+(M*M*np.log(np.abs((x-M*M)/(x+M*M))+1e-14) if M>0 else 0)  # int 2x^2/(x^2-M^4)dx
        fF=lambda y:y/(np.exp(y/T)+1)*G(4*k*y)/(2*k*y); fB=lambda y:(lambda w:y*y/w/(np.exp(w/T)-1)*(G(2*k*(w+y))-G(2*k*(w-y)))/(2*k*y))(np.sqrt(y*y+M*M))
        ys=np.linspace(1e-4,30*T,6001); r+=C/k/(8*np.pi**2)*(np.trapezoid(fF(ys),ys)+np.trapezoid(fB(ys),ys))
    return r
k,T=3.,1.; print('   checks: T=1 GeV,p=3 GeV: %.3e, low-T formula (W+Z) %.3e;  T=1 TeV p=3 TeV: V=%.4e T, (3g^2+g\'^2)T^2/(32p)=%.4e T'%(V(k,T),-(7*np.pi**2/45)*k*T**4*(g2/2/(np.sqrt(g2)/2*246)**4+(g2+gp2)/4/(np.sqrt(g2+gp2)/2*246)**4),V(3000.,1000.)/1000,(3*g2+gp2)/32/3))
Ts=np.r_[np.linspace(20,155,46),np.linspace(156,159.4,8)]
for n in ms:
    m=ms[n][0]*1e-9; print('   %s: nu->S through V=d p, per neutrino'%n)
    for x in(.5,1,2,3.15,6):
        De=np.array([d*x*T-V(x*T,T) for T in Ts]); mt=m*np.sqrt(1-(Ts/159.5)**2); s=''; Pt=0
        for i in np.where(np.diff(np.sign(De)))[0]:
            Tr=Ts[i]-De[i]*(Ts[i+1]-Ts[i])/(De[i+1]-De[i]); sl=abs((De[i+1]-De[i])/np.log(Ts[i+1]/Ts[i])); mr=np.interp(Tr,Ts,mt); Pr=2*np.pi*mr**2/(H(Tr*1e9)*1e-9*sl); Pt+=Pr; s+=' T_res=%.0f GeV P=%.1e'%(Tr,Pr)
        Gm=.02*Ts; bg=np.trapezoid(mt**2*Gm/(De**2+Gm**2/4)/(H(Ts*1e9)*1e-9*Ts),Ts); print('      p/T=%-4g V/(d p) at 100, 158 GeV: %.2f, %.2f ;%s ; with width .02T, 20-159 GeV: %.1e'%(x,V(x*100,100.)/(d*x*100),V(x*158,158.)/(d*x*158),s or ' no resonance',bg))
print('5. INHOMOGENEITIES')
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex); I2=np.eye(2)
sg=lambda a:a[0]*sx+a[1]*sy+a[2]*sz
def mode(P,m,h):  # eigenvector of the |E|=E_- branch with helicity h/2 (h=-1: E=E_-, h=+1: E=-E_-)
    P=np.array(P,float); p=np.linalg.norm(P); w,v=np.linalg.eigh(sg(P/p)); chi=v[:,0 if h<0 else 1]; M=np.array([[-h*p,m],[m,-h*(1+d)*p]]); w,v=np.linalg.eigh(M); j=np.argmin(abs(w-(-h)*E(p,m))); return np.kron(v[:,j],chi),w[j]
def dH(P1,P2,m,kind):  # operator between field momenta P2->P1; symmetrised gradients
    A=np.zeros((4,4),complex); Pm=(np.array(P1)+P2)/2; o=np.array([[0,1],[1,0]])
    if isinstance(kind,str): return np.kron(np.diag([1,1+d]),-sg(Pm))+m*np.kron(o,I2)
    # frame velocity u=x-hat e^{ikx}: L=S^dag m(1+sigma.u)nu+h.c. and -d S-bar(uslash u.p)S, first order, E->0 dropped (E=0 on the crossing)
    n=np.array(kind,float); return m*np.kron(o,sg(n))+d*np.kron(np.diag([0,1]),-(n@Pm)*I2)
m=1.; pF=m/np.sqrt(1+d); print("   pair element nu(p)+nubar(p'), total momentum k, p near p_F, both energies about 0 (m'=1). angle(k,p)=60 deg")
for kk in(.2,.1,.05,.025):
    kv=kk*np.array([np.sin(np.pi/3),0,np.cos(np.pi/3)]); P1=np.array([0,0,pF])+kv/2; P2=np.array([0,0,pF])-kv/2; a,e1=mode(P1,m,-1); b,e2=mode(P2,m,1)
    print('     k=%.3f: |lapse|=%.2e (/k^2 %.3f)  |frame along k|=%.2e (/k %.3f)  |frame across k|=%.2e (/k %.3f)  energies %.3f %.3f'%(kk,abs(a.conj()@dH(P1,P2,m,'lapse')@b),abs(a.conj()@dH(P1,P2,m,'lapse')@b)/kk**2,*sum([[x,x/kk] for x in(abs(a.conj()@dH(P1,P2,m,kv/kk)@b),abs(a.conj()@dH(P1,P2,m,(np.cos(np.pi/3),0,-np.sin(np.pi/3)))@b))],[]),e1,-e2))
print('   crossing probability per mode (Landau-Zener, small): 2 pi V^2/|d(E+E\')/dt|, d/dt=2 p_F H. B, today')
m=ms['B'][0]
for kn,kp in(('1/Mpc',1/1.5637e29),('1/kpc',1/1.5637e26)): print('     k=%s: k/m\'=%.0e ; phi=1e-5: %.0e ; frame velocity 1e-2 (upper bound V=u k): %.0e'%(kn,kp/m,2*np.pi*(1e-5*kp**2/m)**2/(2*m*H0),2*np.pi*(1e-2*kp)**2/(2*m*H0)))
