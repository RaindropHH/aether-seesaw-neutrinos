"""my own evaluation of khronon and vector bounds + c1 needed, from the formulas in fit_external/results.md, with own quadrature; W0 from the energy of a tilted gas via boosted distribution instead of tilted dispersion:
W0=-(1/3)<D eps w> (validation, referee) ; W_inf=W0-<D q w^2/v>/(3a^4). Late limit by hand: (2/3) n sum(m')/rho_m."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import numpy as np,sys
sys.path[:0]=[CROOT+'/setup',CROOT+'/validation']
import aefit
K=8.617333262e-5; T0=(4/11)**(1/3)*2.7255*K*(3.044/3)**.25; og=2.4729793e-5; onu=og*7/8*(4/11)**(4/3)*3.044/3
q=np.linspace(1e-4,45,60001); f=1/(np.exp(q)+1); dq=q[1]-q[0]; nrm=7*np.pi**4/120; d=.01
fp=-np.exp(q)/(np.exp(q)+1)**2
def b(mu,wb,wc,z):
    a=1/(1+z); r=P=W0=I=0
    for m in aefit.mprime(mu)/T0:
        R=np.sqrt((d*q/2)**2+(a*m)**2); e=q+d*q/2-R; v=1+d/2-d*d*q/4/R; w=1-v*e/q
        g=lambda h:h.sum()*dq/nrm*onu
        r+=g(q*q*f*e); P+=g(q*q*f*q*v)/3; W0+=-g(q**3*fp*e*w)/3; I+=-g(q**3*fp*q*w*w/v)/3
    den=(wb+wc)*a+4/3*og+r+P; return 2/3*W0/den,2/3*(W0+I)/den
for n,mu,wb,wc in (('B',.1,None,None),('A',0.,None,None)):
    import json; p=json.load(open(CROOT+'/fit_profiles/results/CMB+desi__hm15__%s__x=0.0001.json'%n))['params']; wb,wc=p['omega_b'],p['omega_cdm']
    Z=np.concatenate([[0,.1,.3],np.arange(1,100,1),np.arange(100,400,3)]); x=np.array([b(mu,wb,wc,z) for z in Z]); c=x/(1-1.5*x); i,j=c.argmax(0)
    print(n,'khronon %.4e at z=%g ; vector (c1->0) %.4e at z=%g ; by hand late limit %.3e'%(c[i,0],Z[i],c[j,1],Z[j],2/3*aefit.mprime(mu).sum()/93.14*(3.044/3)**.75/(wb+wc)))
