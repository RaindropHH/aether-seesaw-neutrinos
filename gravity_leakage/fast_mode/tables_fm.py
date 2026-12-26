from common_fm import *
X=X0(1e11); CC={n:crit(BM[n][0]) for n in BM}
print('X0(1e11)=%.3e c_crit=%.3e'%(X,CC['A']))
for n in BM: print(n,'c2=%.4g s0=%.2f'%(C2[n],s0(C2[n],2e-7)),'s1 at c1min=%.1f, at c1=c2 %.1f'%tuple(np.sqrt(q/2e-7) for q in (C1MIN[n],C2[n])))
print('== k13 (units X0) for the three regulators')
for n in BM:
    l=s0(C2[n],2e-7)
    for nm,c1 in KIND(n)+[('v1: c1=c14',2e-7)]:
        t=None if c1 is None else np.sqrt(c1/2e-7); v=[k13(r,l,t) for r in('energy','sphere','k')]; print('  %s %-13s energy %+.4f sphere %+.2f wave number %+.2f | Dc13 at 1e10: %+.1e %+.1e %+.1e ; 1e11: %+.1e %+.1e %+.1e | Lambda max'%(n,nm,*v,*[q*X0(1e10) for q in v],*[q*X for q in v]),*['%.2e'%lamc13(q) for q in v],'| k_sc %.2e, /3 %.2e'%(ksc2(C2[n],2e-7,c1),ksc2(C2[n],2e-7,c1)/3))
print('== limits [GeV], xi=0,1/6,1')
for n,(d,mu,NS) in BM.items():
    for cs,e,lab in CASES:
        for xi in(0.,1/6,1.):
            os_=[lims2(cs,C2[n],d,CC[n],xi=xi,eta=e,NS=NS,c1=c1) for _,c1 in KIND(n)]; o=os_[0]
            print('  %s %-9s xi=%.2f flav %.2e face %.2e egam %.2e nue %.2e | c13 '%(n,lab,xi,o['flav'],o['face'],o['egam'],o['nue']),' '.join('%.2e'%q['c13'] for q in os_),'| ksc/3',' '.join('%.2e'%(q['ksc']/3) for q in os_),'| ALL',' '.join('%.2e'%natural(q) for q in os_),'| PUBL',' '.join('%.2e'%natural(q,False) for q in os_))
print('== sizes at 1e11 (and 1e10): v_g-v_e, v_numu-v_nutau')
for n in BM:
    for cs,e,lab in CASES: a,b,_=coef2(cs,C2[n],2e-7,eta=e); print('  ',n,lab,*['%+.2e'%lowE(L,a,b)[i] for i in(1,0) for L in(1e11,1e10)],' ratio flavour/crit %.2g %.2g, face value %.2g %.2g ; egam/limit %.2g'%(*[abs(lowE(L,a,b)[0])/q for q in(CC[n],2e-31) for L in(1e11,1e10)],abs(lowE(1e11,a,b)[1])/C6))
print('== dependence on c14, reference case and (i)')
for n,(d,mu,NS) in BM.items():
    for c14 in(2e-7,2e-8,3.2e-9,1e-10,1e-11,1e-12):
        for nm,c1 in KIND(n):
            q,p=[lims2(cs,C2[n],d,CC[n],c14,c1=c1,NS=NS) for cs in('eta','sym')]; print('  %s c14=%.1e %-13s ksc %.2e /3 %.2e | c13 (k) %.2e | natural ref %.2e, (i) %.2e'%(n,c14,nm,q['ksc'],q['ksc']/3,q['c13'],natural(q),natural(p)))
print('== c14 floor: smallest c14 with Lambda<ksc/3 ; smallest with the wave-number c13 natural')
from scipy.optimize import brentq
for L in(1e9,1e10,2e10,5e10,1e11):
    for n in BM:
        r=[]
        for nm,c1 in KIND(n):
            f=lambda x:np.log(ksc2(C2[n],np.exp(x),c1)/3/L); g=lambda x:np.log(lamc13(k13('k',s0(C2[n],np.exp(x)),None if c1 is None else np.sqrt(c1/np.exp(x))))/L); r.append('%s %.1e / %.1e'%(nm,np.exp(brentq(f,-60,-10)),np.exp(brentq(g,-60,-10)) if g(-60)<0<g(-10) else 0))
        c14v=np.geomspace(1e-14,2e-7,2000); print('  L=%.0e'%L,n,'; '.join(r),'; v1 formula c1=c14 %.1e'%c14v[np.argmax(ksc(C2[n],c14v)/3>L)])
print('== single-proton limits: Gagnon-Moore',{n+l:'%.1e'%(M*np.sqrt(16*np.pi**2*1.4e-23/coef2(cs,C2[n],2e-7,eta=e)[0])) for n in BM for cs,e,l in CASES}); 
print('   Moore-Nelson c13>-4e-15 (graviton slower than light, sign convention of v1): khronon wave number',{n:'%.1e'%(M*np.sqrt(16*np.pi**2*4e-15/abs(k13('k',s0(C2[n],2e-7))))) for n in BM})
print('== loops for c14, c2, energy cut-off (calc_hidden formulas): Delta c14/c14 and Delta c2/c2 at 1e11')
import io,contextlib,os
h=os.getcwd(); os.chdir(__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/calc_hidden'); sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()): from assemble import B,s_L,s_T
import sympy as sp; os.chdir(h)
for n in BM:
    l=s0(C2[n],2e-7)
    for nm,c1 in KIND(n)+[('v1',2e-7)]:
        v={k:float(sp.limit(B[k],s_T,sp.oo).subs(s_L,l)) if c1 is None else float(B[k].subs({s_L:l,s_T:np.sqrt(c1/2e-7)})) for k in('c14','c2')}; print('  ',n,nm,'beta14 %.3g beta2 %.3g -> %.1e %.1e ; power counting for the wave-number cut-off max(s0,s1)*X0/c14 = %.1e'%(v['c14'],v['c2'],v['c14']*X/2e-7,v['c2']*X/C2[n],max(l,0 if c1 is None else np.sqrt(c1/2e-7))*X/2e-7))
