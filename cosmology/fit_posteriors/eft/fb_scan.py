from eftrun import *
import json
x=lambda c:[None,.0226,.112,np.log(21.),.96,.09,c]; g=run(x(0),70.,None,acc=1.); np.savez(HERE+'fb_gr.npz',**g); O={}
for t in (3e-3,1e-3,3e-4,1e-4,1e-5):
    for n,c,e in (('H1',.004,.01),('H2',.04,.01),('H3',.004,.1)):
        a=run(x(c),70.,t,eta=e,acc=1.); r={k:a[k][2:]/g[k][2:]-1 for k in('tt','ee','pp')}; np.savez(HERE+'fb_%s_%g.npz'%(n,t),l=np.arange(2,2+len(r['tt'])),**r)
        o=dict(TT_low_min=float(100*r['tt'][:27].min()),TT_l2=float(100*r['tt'][0]),TT_l10=float(100*r['tt'][8]),TT_30_50=[float(100*r['tt'][28:49].min()),float(100*r['tt'][28:49].max())],pp_max=float(100*r['pp'][:1500].max())); O['%s ton=%g'%(n,t)]=o; print(n,t,{k:np.round(v,1).tolist() for k,v in o.items()},flush=True)
json.dump(O,open(HERE+'fb_scan.json','w'),indent=1)
