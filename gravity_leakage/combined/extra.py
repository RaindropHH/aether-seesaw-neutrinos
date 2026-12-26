from grid import *
B={'A':(1e-2,0.,2),'B':(1e-2,.1,3)}
print('Lmax from flavour with the paper value c_tautau=1e-29, xi=0 ; then for shift 0.2')
for n,(d,mu,NS) in B.items():
    c2=c2req(d,mu); C5=ccrit(d); print(n,{s:'%.1e / %.1e'%(lim2(s,c2,2e-7,d,1e-29,NS=NS)['tau'],lim2(s,c2,2e-7,d,ccrit(d,.2),NS=NS)['tau']) for s in ('O4','k','c2','LV')})
    v=XG*c2*np.abs(TG[:,0,1]); print('   paper coefficient c2 with full running, 1e-29: %.1e ; 3e-29: %.1e'%(Lg[np.argmax(v>1e-29)],Lg[np.argmax(v>C5)]))
    cg=np.geomspace(1e-13,2e-7,120)
    for s in ('O4','k'):
        for lab in ('1','sL/4','sL'):
            t=np.array([min(lim2(s,c2,x,d,C5,{'1':1.,'sL/4':max(1,s0(c2,x)/4),'sL':s0(c2,x)}[lab],NS)[k] for k in KEYS) for x in cg]); i=t.argmax(); print('   best c14 for the widest window:',s,'s_T=',lab,': c14=%.1e Lmax=%.1e ; smallest c14 with Lmax>2.2e8: %.1e'%(cg[i],t[i],cg[np.argmax(t>2.2e8)]))
print('S-loop alone: Dc13 at 1e10,1e11 GeV',[['%.1e'%(2*.01*N/6*X0(L)) for L in (1e10,1e11)] for N in (2,3)])
print('loop corrections to c14 (calc_hidden beta_14=-(20-14)/3=-2 at s_T=1, energy cut-off): Dc14/c14 at 1e11 = %.1e'%(-2*X0(1e11)/2e-7))
