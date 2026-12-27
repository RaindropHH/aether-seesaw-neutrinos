from oldcamb import *
a=run(eft=False); print(a.get('err'),a['out'][-1500:],a['t'],{k:(v if np.isscalar(v) else v[[2,10,200]]) for k,v in a.items() if k not in('out',)})
b=run(lam=.004,eta=.01,ton=1e-8); print(b.get('err'),b['out'][-1500:],b['t'])
if 'tt' in b: print([(l,round(100*(b['tt'][l]/a['tt'][l]-1),2),round(100*(b['pp'][l]/a['pp'][l]-1),2)) for l in (2,5,10,20,50,100,200,400)])
