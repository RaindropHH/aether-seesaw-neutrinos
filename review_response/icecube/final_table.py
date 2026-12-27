"""c_crit(r), dilution factors, Lambda for A and B, tuning. Reads scan_*.npz."""
import io,contextlib,numpy as np
from report import table
from lam import Lmax,cpred
with contextlib.redirect_stdout(io.StringIO()):
    R,X=table('scan_r.npz'); K,_=table('scan_k.npz'); K2,_=table('scan_k2.npz'); D,_=table('scan_d.npz'); O,_=table('scan_o.npz')
get=lambda T,o,d,mid,s,k='std':T['%s %s delta=%.0e %s sign c %s'%(o,k,d,mid,s)]
i13=int(np.argmin(abs(X-1/3))); base={(o,s):get(R,o,.01,'r=0',s)['BF10'].max() for o in('NO','IO') for s in'+-'}
print('own HESE limit without aligned term, weakest over x:',{k:'%.1e'%v for k,v in base.items()},'published 2e-31')
print('\n1. delta=0.01, uniform reduction r. c_crit from BF>10 (HESE-7.5), range over ordering and sign')
print('   r     weakest x (own)      x=1/3               x=0                 x=1               | dilution=c(r)/c(0)  2e-31 x dilution')
DIL={}
for r in (1,.3,.1,.03,0):
    A=[(get(R,o,.01,'r=%g'%r,s)['BF10'],o,s) for o in('NO','IO') for s in'+-']; f=lambda j:'%.1e-%.1e'%(min(a[0][j] for a in A),max(a[0][j] for a in A))
    w=[a[0].max() for a in A]; di=[a[0].max()/base[a[1],a[2]] for a in A]; DIL[r]=di; print('  %4g   %.1e-%.1e     %s     %s     %s  | %.0f-%.0f   %.1e-%.1e'%(r,min(w),max(w),f(i13),f(0),f(-1),min(di),max(di),2e-31*min(di),2e-31*max(di)))
print('\n2. other criteria at r=1 (weakest over x / x=1/3 / x=0), NO, sign -')
q=get(R,'NO',.01,'r=1','-'); 
for k in('BF3','BF10','BF31.6','M95','M95s'): print('   %-7s %.1e / %.1e / %.1e ; x without any limit:'%(k,q[k].max(),q[k][i13],q[k][0]),[float(round(a,2)) for a in X[~np.isfinite(q[k])]])
print('\n3. constant counterterm tuned at 100 TeV: weakest x, BF>10, dilution')
FL=[]
for T,rs in((K,('0.10','-0.00','-0.10','-1.00')),(K2,('0.02','0.04','0.06'))):
    for r in rs:
        v=[get(T,'NO',.01,'counterterm, r(100 TeV)='+r,s)['BF10'].max() for s in'+-']; print('   r100=%s: own %.1e/%.1e  dilution %.0f/%.0f'%(r,*v,v[0]/base['NO','+'],v[1]/base['NO','-'])); FL.append(v[1]/base['NO','-'])
fl=min(FL); print('   smallest dilution reached: %.0f -> c_crit cannot fall below about %.1e (published limit x dilution)'%(fl,2e-31*fl))
print('\n4. delta dependence, r=1, NO, sign -: dilution x 2e-31 (weakest x)  | paper c_crit')
for d,p in((2e-6,2.3e-31),(1e-4,1.7e-30),(1e-3,1.6e-29),(5e-2,7.7e-28)): print('   %.0e  %.1e | %.1e'%(d,2e-31*get(D,'NO',d,'r=1','-')['BF10'].max()/base['NO','-'],p))
print('\n5. theta23 in 0.43-0.59, delta_CP free: weakest x',['%s%s %.1e'%(o,s,get(O,o,.01,'r=1',s,'wide')['BF10'].max()) for o in('NO','IO') for s in'+-'])
print('\n6. largest natural Lambda [GeV], case (iii) eta=c2, xi=0; predicted c_tautau at 1e10 GeV:',{b:'%.1e'%cpred(b,'iii',1e10) for b in'AB'})
m=lambda r:float(np.exp(np.mean(np.log(DIL[r])))); rows=[('r=%g'%r,2e-31*m(r)) for r in(1,.3,.1,.03,0)]+[('best cancellation by a constant',2e-31*fl)]
for n,c in rows: print('   %-32s c_crit=%.1e  A %.1e  B %.1e'%(n,c,Lmax('A','iii',c),Lmax('B','iii',c)))
for n,c in(('own BF>10, r=1, weakest x',q['BF10'].max()),('own BF>10, r=1, (0:1:0)',q['BF10'][0]),('own BF>10, r=1, (1:0:0)',q['BF10'][-1]),('MESE SPL 95%, r=1, (1:2:0)',q['M95s'][i13]),('MESE BPL 95%, r=1, (1:2:0)',q['M95'][i13]),('MESE SPL 95%, r=1, (0:1:0)',q['M95s'][0])): print('   %-32s c_crit=%.1e  A %.1e  B %.1e'%(n,c,Lmax('A','iii',c),Lmax('B','iii',c)))
print('   other cases at r=1, c_crit=%.1e:'%rows[0][1],{b+' '+k:'%.1e'%Lmax(b,k,rows[0][1]) for b in'AB' for k in('i','ii','iii','iii eta=delta','iv')})
print('\n7. tuning. Smallest |r| for which Lambda=1e10 GeV passes (c_crit = 2e-31 x dilution, linear in r):')
for b in'AB':
    for L in(1e10,2e10):
        need=abs(cpred(b,'iii',L))/(2e-31*m(1)); print('   %s Lambda=%.0e: |r|>%.2f ; '%(b,L,need),'passes even at the best constant cancellation' if abs(cpred(b,'iii',L))<2e-31*fl else 'fails only if a counterterm cancels %.0f-%.0f%% of the loop'%(100*(1-need),100*(1+need)))
print('   counterterm of non-logarithmic natural size y^2/8pi^2: 1/ell = %.0f%% of the loop at 100 TeV (ell=14.6) -> r=%.2f-%.2f'%(100/14.6,1-1/14.6,1+1/14.6))
for r in(.3,.1,.03): print('   r=%g needs a tuning of 1/r = %.0f ; Lambda falls by sqrt(r) = %.2f'%(r,1/r,r**.5))
