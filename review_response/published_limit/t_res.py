from pubfit import *
import re
for q in ('massless_late','massless_early','mnu_late','mnu_early'):
    m,w=q.split('_'); e=PEmu(m,w,hold=0); f=sorted(glob.glob(HERE+'/design/%s/????.npz'%q)); D=[np.load(a) for a in f]; X=np.array([d['x'] for d in D]); n=np.array([int(os.path.basename(a)[:4]) for a in f]); W=e.B(X); TT=np.array([d['tt'] for d in D]); r=(W@e.C['tt'])/np.where(TT>0,TT,1)-1; T=np.sqrt((((X[:,:6]-X0-SL*X[:,6:7])/SC)**2).mean(1))
    a=100*abs(r[:,[220,1000,1600,2000,2400]]).max(1); print(q,'median max|dTT/TT| %',np.median(a),'worst',np.sort(a)[-8:].round(2)); 
    for i in np.argsort(-a)[:6]: print('  ',n[i],'A %.4f lr %.2f T %.1f'%(X[i,6],X[i,7],T[i]),np.round(100*r[i,[220,500,1000,1600,2000,2400]],2),'mnu' if m=='mnu' else '',X[i,8:] )
    k=T<1.2; print('  T<1.2:',k.sum(),'median',np.median(a[k]),'sorted top',np.sort(a[k])[-6:].round(2))
