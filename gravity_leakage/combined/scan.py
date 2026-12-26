from lib import *
print('== flavour criterion c_crit(delta) (|c_tautau| shifting a flavour fraction by 0.05 / 0.2 at 100 TeV; 0.05 at 1 PeV)')
ds=np.geomspace(1e-7,.1,25); CC=np.array([ccrit(d) for d in ds]); 
for d in (1e-7,1e-6,1e-5,1e-4,1e-3,1e-2,.05): print('  delta=%.0e  %.1e  %.1e  %.1e'%(d,ccrit(d),ccrit(d,.2),ccrit(d,.05,1e15)))
print('== benchmarks, c14=2e-7, s_T=1 : largest Lambda [GeV] for each condition')
B={'A':(1e-2,0.,2),'B':(1e-2,.1,3)}
for n,(d,mu,NS) in B.items():
    c2=c2req(d,mu); cc=ccrit(d); print(f'-- {n}: c2 required {c2:.3e}, s0={s0(c2,2e-7):.1f}, c_crit={cc:.2e}, Sum m\'={Smp(d,mu):.4f} eV')
    for sch in ('O4','k','c2','LV'):
        for xi in (0.,1/6,1.):
            a,b,k=coef(sch,c2,2e-7,xi); o=limits(sch,c2,2e-7,d,cc,xi,NS=NS); lo=lowE(1e11,a,b)
            print(f'  {sch:3s} xi={xi:4.2f} V-F {a:+.2e} S-F {b:+.2e} c13 {k:+.2f} | 1e11: v_mu-v_tau {lo[0]:+.1e} v_g-v_e {lo[1]:+.1e} v_e-v_nu {lo[2]:+.1e} | Lmax:',' '.join(f'{q}={v:.1e}' for q,v in o.items() if q!='c13sign'))
print('== benchmark table: v_gamma-v_e , v_numu-v_nutau (after running), Dc13 at 1e9,1e10,1e11,1e13')
for n,(d,mu,NS) in B.items():
    c2=c2req(d,mu)
    for sch in ('O4','k','c2','LV'):
        a,b,k=coef(sch,c2,2e-7); print(' ',n,sch,'v_V-v_F at Lambda',*['%+.1e'%(a*X0(L)) for L in (1e9,1e10,1e11,1e13)],'| v_g-v_e',*['%+.1e'%lowE(L,a,b)[1] for L in (1e9,1e10,1e11,1e13)],'| flavour',*['%+.1e'%lowE(L,a,b)[0] for L in (1e9,1e10,1e11,1e13)],'| c13',*['%+.1e'%(k*X0(L)) for L in (1e9,1e10,1e11,1e13)])
print('== dependence on c14 and s_T (benchmark A,B): Lmax = min over {tau,egam,nue,c13,ksc}, and which one')
KEYS=('tau','egam','nue','c13','ksc')
best=lambda o:min((o[k],k) for k in KEYS)
for n,(d,mu,NS) in B.items():
    c2=c2req(d,mu); cc=ccrit(d)
    for c14 in (2e-7,2e-8,3.2e-9,1e-9,1e-10):
        print(' ',n,'c14=%.1e'%c14,' '.join('%s,sT=%s: %.1e (%s)'%(sch,'1' if sT==1 else 'sL',*best(limits(sch,c2,c14,d,cc,0.,sT,NS))) for sch in ('O4','k') for sT in (1.,s0(c2,c14))))
print('== extragalactic gravitational Cherenkov (graviton slower), |c13|<4e-19, s_T=1:',{n+sch:'%.1e'%(M*np.sqrt(16*np.pi**2*4e-19/abs(coef(sch,c2req(d,mu),2e-7)[2]))) for n,(d,mu,_) in B.items() for sch in('O4','k')})
