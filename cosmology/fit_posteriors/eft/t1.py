from eftrun import *
x=[None,.02238,.1183,3.045,.968,.055,2.5e-3]; T={}
for n,a in dict(gr=(None,),e8=(1e-8,),e7=(1e-7,),e2=(1e-2,)).items():
    t=time.time(); T[n]=run(x,68.45,a[0]); print(n,'%.1fs'%(time.time()-t),T[n]['thstar'],flush=True)
t=time.time(); T['e2rgr']=run(x,68.45,1e-2,skip=False); print('%.1fs'%(time.time()-t))
for e in (1e-3,1e-4): T['eta%g'%e]=run(x,68.45,1e-2,eta=e)
for l in (2,5,10,30,100,200,500,1000,1500,2000,2500):
    print(l,*['%s %.4f %.4f %.4f |'%(n,*[(T[n][k][l]/T['gr'][k][l]-1)*100 for k in('tt','ee','pp')]) for n in T if n!='gr'])
