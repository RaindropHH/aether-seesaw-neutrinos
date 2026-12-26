from eftrun import *
x=[None,.02238,.1183,3.045,.968,.055,2.5e-3]; T={}
for n,(ton,eta,acc) in {'e8 1e-4 1.3':(1e-8,1e-4,1.3),'e2 1e-4 1.3':(1e-2,1e-4,1.3),'e8 1e-4 1':(1e-8,1e-4,1.),'e2 1e-4 1':(1e-2,1e-4,1.),'e8 1e-3 1':(1e-8,1e-3,1.),'e2 1e-3 1':(1e-2,1e-3,1.)}.items():
    t=time.time(); T[n]=run(x,68.45,ton,eta=eta,acc=acc); print(n,'%.1fs'%(time.time()-t),flush=True)
for l in (2,5,10,30,100,200,500,1000,1500,2000,2500):
    print(l,*['%s %.4f %.4f %.4f |'%(s,*[(T['e2 '+s][k][l]/T['e8 '+s][k][l]-1)*100 for k in('tt','ee','pp')]) for s in ('1e-4 1.3','1e-4 1','1e-3 1')])
