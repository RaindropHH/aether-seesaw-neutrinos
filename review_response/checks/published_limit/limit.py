"""95% limit from the profile + Laplace volume; prior flat in log10 c2 from -13 to 0.1 (and flat in c2)"""
import json,sys,numpy as np; from scipy.interpolate import PchipInterpolator as Pc
for f in sys.argv[1:]:
    R=json.load(open(f)); g0=R[0]
    for t in sorted(set(r[0] for r in R[1:])):
        q=sorted([r for r in R[1:] if r[0]==t],key=lambda r:r[1]); c=np.array([0]+[r[1] for r in q]); x=np.array([g0[2]]+[r[2] for r in q])-g0[2]; v=np.array([g0[3]]+[r[3] for r in q])-g0[3]
        l=np.linspace(-13,np.log10(c[-1]),40001); C=10**l
        for n,y in (('profile only',x),('with volume',x+v)):
            L=np.exp(-.5*Pc(c,y)(C)); S=np.cumsum(L); S/=S[-1]; a=np.linspace(0,c[-1],20001); La=np.exp(-.5*Pc(c,y)(a)); m=(a*La).sum()/La.sum()
            print('ton %.0e %-13s log c2 95%% %.2f = %.2e  P(c2>1e-3) %.3f | flat prior mean %.2e sd %.2e | dchi2:'%(t,n,np.interp(.95,S,l),10**np.interp(.95,S,l),1-np.interp(-3,l,S),m,np.sqrt(((a-m)**2*La).sum()/La.sum())),np.round(y,2))
