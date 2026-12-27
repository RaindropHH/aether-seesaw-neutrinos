"""outlier of the hold-out test (early, A=.0015, rho=.21): scan in A and rho around it with the direct code, unlensed-independent: TT at high l relative to the emulator"""
from pubfit import *
from emdesign import one
from multiprocessing.pool import ThreadPool
e=PEmu('massless','early',hold=4); x0=[x for x,d in e.held if abs(x[6]-.0015)<1e-4 and abs(x[7]+.67)<.02][0]; J=[]
for A in (.0002,.0008,.0012,.0014,.0016,.002,.003): x=x0.copy(); x[6]=A; J.append((x,{}))
for lr in (-3,-1.2,-.5,-.2): x=x0.copy(); x[7]=lr; J.append((x,{}))
for k in (dict(acc=2.),dict(lacc=2.),{}): J.append((x0,k))
x=x0.copy(); x[:6]=X0+SL*x[6]; J.append((x,{}))
def f(j):
    x,k=j; d=one(x,1e-8,timeout=900,**k); W=e.B(x[None]); l=[600,1000,1500,2000,2400]; return ('A %.4f lr %.2f %s'%(x[6],x[7],k),'emu/direct-1 %% TT',np.round([100*((W@e.C['tt'])[0][q]/d['tt'][q]-1) for q in l],3),'EE',np.round([100*((W@e.C['ee'])[0][q]/d['ee'][q]-1) for q in l],3),'%.0fs'%d['t'])
for r in ThreadPool(2).imap(f,J): print(*r,flush=True)
