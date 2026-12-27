"""how much of the late-switch-on limit is the log prior: dchi2 at benchmark B's c2, 95% limits for several lower ends of the log prior and for a flat prior"""
import json,numpy as np; from scipy.interpolate import PchipInterpolator as Pc
for f,ts in (('prof2_1e-8_r200.json',(1e-8,)),('prof2_late_all.json',(1e-2,)),('prof2_1e-3,3e-2_r200.json',(1e-3,3e-2))):
    R=json.load(open(f)); g=R[0]
    for t in ts:
        q=sorted([r for r in R[1:] if r[0]==t],key=lambda r:r[1]); c=np.array([0]+[r[1] for r in q]); x=np.array([0]+[r[2]-g[2] for r in q]); v=np.array([0]+[r[3]-g[3] for r in q]); F=Pc(c,x+v); P=Pc(c,x); C=np.linspace(0,c[-1],20001); o='ton %.0e chi2-GR at c2=2.47e-3 %+.2f, at 6.3e-4 %+.2f, minimum %+.2f at %.1e;'%(t,P(2.47e-3),P(6.3e-4),P(C).min(),C[P(C).argmin()])
        for lo in (-13,-8,-5): l=np.linspace(lo,np.log10(c[-1]),20001); S=np.cumsum(np.exp(-F(10**l)/2)); o+=' 95%% from %d: %.2e'%(lo,10**np.interp(.95,S/S[-1],l))
        S=np.cumsum(np.exp(-F(C)/2)); print(o,' flat: %.2e'%np.interp(.95,S/S[-1],C))
