"""public March-2019 EFTCAMB against the curves of Fig. 1 of 2005.14705, for several switch-on times"""
from oldcamb import *
import json
P=json.load(open(__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology/fit_posteriors/eft/fbcompare.json')); tl=np.array(P['ell_TT']); pl=np.array(P['ell_pp']); g=run(eft=False); O={}
from concurrent.futures import ThreadPoolExecutor as TP
J=[(n,c,e,t) for n,c,e in (('H1',.004,.01),('H2',.04,.01),('H3',.004,.1)) for t in (1e-2,1e-3,1e-4,1e-5,1e-8)]
R=list(TP(4).map(lambda j:run(lam=j[1],eta=j[2],ton=j[3]),J))
for (n,c,e,t),a in zip(J,R):
    if t==1e-2: print(n,'PUBLISHED TT',np.round(P[n]['published TT'],1),'pp',np.round(P[n]['published pp'],1))
    if 'tt' not in a: print(n,t,a); continue
    T=100*(a['tt'][tl]/g['tt'][tl]-1); L=100*(a['pp'][pl]/g['pp'][pl]-1); d=np.sqrt(np.mean((T-P[n]['published TT'])**2)),np.sqrt(np.mean((L-P[n]['published pp'])**2))
    O['%s_%g'%(n,t)]=dict(TT=T.tolist(),pp=L.tolist(),rmsTT=d[0],rmspp=d[1],s8=a['s8']); print('  on at a=%-6g TT'%t,np.round(T,1),'pp',np.round(L,1),'rms %.2f %.2f'%d,'s8',a['s8'],'%.1fs'%a['t'],flush=True)
print('LCDM s8',g['s8']); json.dump(O,open('t_fig1.json','w'),indent=1)
