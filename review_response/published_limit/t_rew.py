"""early switch-on: importance reweighting of the emulated posterior with the direct runs of t_direct.py. D=chi2(emulated)-chi2(direct) as a function of c2 (binned mean of exp(D/2), linear between the bins; eta>1e-3 separate).
Note: rho=c2/eta is limited to 50 in emulator and direct runs."""
from pubfit import *
w,full=sys.argv[1],'_desfull'; d='BKP+lens+DES+Pth'; R=json.load(open('t_direct_massless_%s_%s.json'%(w,d))); c=10**np.array([r[1] for r in R]); D=np.array([sum(r[3]) for r in R]); et=np.array([r[2] for r in R]); st=et<np.log10(c)-.7
ed=np.array([0,2e-3,3.5e-3,5e-3,1e-2]); W=[];C=[]
for a,b in zip(ed[:-1],ed[1:]):
    k=(c>=a)&(c<b)&st
    if k.sum()<2: continue
    W.append(np.exp(D[k]/2).mean()); C.append(c[k].mean()); print('c2 %.1e-%.1e n %d weight %.2f +- %.2f'%(a,b,k.sum(),W[-1],np.exp(D[k]/2).std()/np.sqrt(k.sum())))
e=PEmu('massless',w)
from desemu import DesFull
P=PPost(e,d,des=DesFull()); Y=np.load(HERE+'/post/massless_%s_%s_hor%s.npz'%(w,d,full))['Y'].reshape(-1,P.d).astype(float); v,o,X,DD,om,c2,eta,F=P.m2l(Y,parts=True); stiff=eta<c2/5
u=np.where(stiff,np.interp(c2,C,W),1.); u/=u.sum()
def q(x,p=.95): i=np.argsort(x); return np.interp(p,np.cumsum(u[i]),x[i])
def ms(x): m=(u*x).sum(); return m,np.sqrt((u*(x-m)**2).sum())
print(w,'reweighted: log c2 95%% %.2f, log eta 95%% %.2f, 1-Gc/GN 95%% %.2e'%(q(Y[:,7]),q(Y[:,8]),q(1-F)),'H0 %.2f+-%.2f'%ms(DD[:,0]),'Om %.4f+-%.4f'%ms(om),'s8 %.4f+-%.4f'%ms(DD[:,2]),'log c2 mean %.2f+-%.2f'%ms(Y[:,7]),'unweighted log c2 95%% %.2f'%np.quantile(Y[:,7],.95))
