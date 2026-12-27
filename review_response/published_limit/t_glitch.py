"""is the outlier a numerical glitch of the public code? same point, tiny changes of the parameters"""
from pubfit import *; from emdesign import one,TON,c2eta,FIX
w=sys.argv[1]; e=PEmu('massless',w,hold=4); H=sorted(e.held,key=lambda q:abs(q[0][6]-float(sys.argv[2])))[0]; x,d=H; P={k:e.B(x)[0]@e.C[k] for k in CL}; print(x)
l=np.array([2,10,30,50,100,200,300,500,800,1200,1600,2000,2400]); s=lambda q:np.round(100*(q['tt'][l]/P['tt'][l]-1),3)
print('design  /emu-1 %',s(d),np.round(100*(d['pp'][[10,100,400]]/P['pp'][[10,100,400]]-1),2))
for dl in (1e-4,-1e-4,1e-3): y=x.copy(); y[6]*=1+dl; r=one(y,TON[w]); print('A*(1+%g)'%dl,s(r))
r=one(x,TON[w],acc=1.3); print('acc 1.3',s(r)); r=one(x,1e-5); print('ton 1e-5',s(r)); r=one(x,TON[w],src=FIX); print('hdotfix',s(r))
