"""Fig.4 of arXiv:2005.14705 (vector curves): marginal posteriors of log10(lambda-1); quantiles, and what a smoothed log-prior posterior from our likelihoods gives"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # folder cosmology/
import numpy as np,json,re,sys
sys.argv=['x',CROOT+'/fit_posteriors/eft/fb_fig4.svg']; exec(open(CROOT+'/fit_posteriors/eft/fbextract.py').read().replace("np.save(sys.argv[2],np.array(P,dtype=object),allow_pickle=True)","").replace("print(i,","(lambda *a:0)(i,"))
nm={6:'BKP+nu',7:'BKP+lens+DES+Pth+nu',8:'BKP+lens+DES+JLA+nu',9:'BKP',10:'BKP+lens+DES+Pth',11:'BKP+lens+DES+JLA'}; quoted={'BKP':'-5.7+-2.9','BKP+lens+DES+Pth':'<-3.2','BKP+lens+DES+JLA':'<-3.1','BKP+nu':'-2.6+0.1-6.7','BKP+lens+DES+Pth+nu':'<-2.8','BKP+lens+DES+JLA+nu':'<-2.8'}; O={}
for i,n in nm.items():
    q=P[i][3]; x=-12.5+(q[:,0]-29.58)/(332.95-29.58)*12.5; y=np.clip((660.9-q[:,1])/(660.9-404.6),0,None); o=np.argsort(x); x,y=x[o],y[o]; g=np.linspace(-13,.1,2000); p=np.interp(g,x,y); c=np.cumsum(p); c/=c[-1]; Q=np.interp([.025,.16,.5,.68,.84,.95,.975],c,g); m=(g*p).sum()/p.sum(); s=np.sqrt(((g-m)**2*p).sum()/p.sum())
    O[n]=dict(x=g[::20].tolist(),p=p[::20].tolist(),q95=float(Q[5]),q68=float(Q[3]),mean=float(m),sd=float(s),peak=float(g[p.argmax()]),frac_above=[float(1-np.interp(t,g,c)) for t in (-3.2,-2.8,-2,-1)],quoted=quoted[n]); print('%-22s quoted %-14s curve: mean %.2f sd %.2f q68 %.2f q95 %.2f peak %.2f  P(>-3.2) %.2f P(>-2.8) %.2f P(>-2) %.2f P(>-1) %.2f'%(n,quoted[n],m,s,Q[3],Q[5],O[n]['peak'],*O[n]['frac_above']))
json.dump(O,open(CROOT+'/fit_posteriors/eft/fbpost.json','w'))
