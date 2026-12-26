from common import *
print('== calibration: published c_tautau=2e-31 at delta=0 shifts a flavour fraction by (60 TeV, 100 TeV, 1 PeV)',['%.3f'%shift(0,2e-31,E) for E in(6e13,1e14,1e15)])
print('== c_crit(delta): calibrated | 0.05 ; then calibrated with aligned term x0.3, x0.1, x0')
for d in (1e-7,2e-6,1e-5,1e-4,1e-3,1e-2,5e-2): print('  %.0e  %.2e | %.2e ;'%(d,crit(d),crit5(d)),' '.join('%.1e'%crit(d,scale=s) for s in(.3,.1,0)))
C2={n:c2req(d,m) for n,(d,m,_) in BM.items()}; CC={n:crit(BM[n][0]) for n in BM}; print('c2',C2,'s0',{n:s0(C2[n],2e-7) for n in C2},'c_crit',CC)
f=lambda o:'flav %.1e (0.05: %.1e, face value 2e-31: %.1e) egam %.1e nue %.1e c13 %.1e ksc %.1e | kVF %+.2e kSF %+.2e k13 %+.2f | natural: all %.1e, no flavour %.1e'%(*[o[k] for k in('flav','f05','face','egam','nue','c13','ksc','kVF','kSF','k13')],natural(o),natural(o,False))
CASES=[('sym',None),('k',None),('eta',None),('eta',.01),('full',None)]
for n,(d,mu,NS) in BM.items():
    print('== benchmark',n)
    for cs,e in CASES:
        for xi in (0.,1/6,1.): print('  %-4s eta=%s xi=%.2f '%(cs,'c2' if cs=='eta' and e is None else e,xi),f(lims(cs,C2[n],d,CC[n],xi=xi,eta=e,NS=NS)))
print('== low-energy sizes at 1e9,1e10,1e11 GeV, xi=0')
for n in BM:
    for cs,e in CASES:
        a,b,k=coef2(cs,C2[n],2e-7,eta=e); print('  ',n,cs,e,'| v_g-v_e',*['%+.1e'%lowE(L,a,b)[1] for L in(1e9,1e10,1e11)],'| v_numu-v_nutau',*['%+.1e'%lowE(L,a,b)[0] for L in(1e9,1e10,1e11)],'| c13',*['%+.1e'%(k*X0(L)) for L in(1e9,1e10,1e11)])
print('== eta threshold: tilt at which the flavour Lambda drops to 1/sqrt2 of the symmetric value, and tilt allowed at 1e11 and 1e10 GeV')
for n,(d,mu,NS) in BM.items():
    a,b,_=coef2('sym',C2[n],2e-7)
    for L in(1e10,1e11):
        F=lambda e:abs(lowE(L,*coef2('eta',C2[n],2e-7,eta=e)[:2])[0]); G=lambda e:abs(lowE(L,*coef2('eta',C2[n],2e-7,eta=e)[:2])[1])
        print('  ',n,'L=%.0e'%L,'eta < %.1e (flavour), %.1e (photon-electron)'%(top(F,CC[n],1e-12,10),top(G,C6,1e-12,10)))
    print('  ',n,'tilt equal to |kSF_sym|: %.1e ; to kSF_k: %.1e'%(24*abs(b),24*coef2('k',C2[n],2e-7)[1]))
print('== Lambda=1e11: passes calibrated flavour / published photon-electron / c13 ?  ratio effect/limit; mu0^2=0')
for cs,e in CASES:
    for xi in (0.,1.):
        print('  ',cs,e,'xi=%g'%xi,' '.join('d=%.0e:%.2g/%.2g'%(d,abs(lowE(1e11,*coef2(cs,c2req(d,0.),2e-7,xi,eta=e)[:2])[0])/crit(d),abs(lowE(1e11,*coef2(cs,c2req(d,0.),2e-7,xi,eta=e)[:2])[1])/C6) for d in(1e-5,1e-4,1e-3,1e-2,5e-2)))
print('== c14 dependence (natural Lambda, all / without flavour), spin-1 speed 1 and s0')
for n,(d,mu,NS) in BM.items():
    for c14 in (2e-7,2e-8,3.2e-9,1e-9,1e-10):
        s=s0(C2[n],c14); print('  ',n,'c14=%.1e'%c14,'ksc(sT=1)=%.1e'%ksc(C2[n],c14),*['%s,sT=%s: %.1e/%.1e;'%(cs,l,natural(lims(cs,C2[n],d,CC[n],c14,sT=t,NS=NS)),natural(lims(cs,C2[n],d,CC[n],c14,sT=t,NS=NS),False)) for cs in('sym','k','eta') for l,t in(('1',1.),('s0',s))])
print('== k13 two regulators at s_T=1 and s0:',{n:['%.2f/%.2f'%(b13(s0(C2[n],2e-7),t),k13K(s0(C2[n],2e-7),t)) for t in(1.,s0(C2[n],2e-7))] for n in BM})
print('== conditional cosmic-ray limits, Lambda max')
mpl=1.22e19; kpc=1.57e35
for lab,q in (('proton galactic 10 kpc',4e-15),('proton 3e11 GeV, 10 Mpc',2*np.sqrt(mpl**2/(3e10**3*1e4*kpc))),('iron 3e11 GeV, 10 Mpc',2*np.sqrt(mpl**2/((3e10/56)**3*1e4*kpc)))): print('  ',lab,'c13>-%.1e'%q,{n+cs:'%.1e'%(M*np.sqrt(16*np.pi**2*q/abs(coef2(cs,C2[n],2e-7)[2]))) for n in BM for cs in('sym','k')})
print('   Gagnon-Moore c1-c1/2<1.4e-23 (single proton):',{n+cs+str(e):'%.1e'%(M*np.sqrt(16*np.pi**2*1.4e-23/coef2(cs,C2[n],2e-7,eta=e)[0])) for n in BM for cs,e in CASES})
print('== S loop Delta c13 at 1e11: ',{n:'%.1e'%(2*.01*BM[n][2]/6*X0(1e11)) for n in BM},' Lambda max from it:',{n:'%.1e'%(M*np.sqrt(16*np.pi**2*C13P/(2*.01*BM[n][2]/6))) for n in BM})
print('== paper estimate for comparison c2 X0(1e11):',{n:'%.1e'%(C2[n]*X0(1e11)) for n in BM},' transfer numt at 1e11',TR(np.log(1e11))[0])
