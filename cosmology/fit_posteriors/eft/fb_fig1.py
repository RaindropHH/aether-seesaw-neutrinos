"""Frusciante & Benetti Tab.I models H1,H2,H3 (massless nu, their Sec.IV cosmology) with EFT perturbations on at a=1e-2 (EFTCAMB default) and a=1e-8: ratio to LCDM"""
from eftrun import *
import json
x=lambda c:[None,.0226,.112,np.log(21.),.96,.09,c]; g=run(x(0),70.,None,acc=1.); O={}
for n,c,e in (('H1',.004,.01),('H2',.04,.01),('H3',.004,.1)):
    for t in (1e-2,1e-8):
        a=run(x(c),70.,t,eta=e,acc=1.); r={k:a[k][2:]/g[k][2:]-1 for k in('tt','ee','pp')}; l=np.arange(2,2+len(r['tt']))
        o=dict(TT_low_min=float(100*r['tt'][:27].min()),TT_low_max=float(100*r['tt'][:27].max()),TT_l2=float(100*r['tt'][0]),TT_l10=float(100*r['tt'][8]),TT_30_50=[float(100*r['tt'][28:49].min()),float(100*r['tt'][28:49].max())],pp_max=float(100*r['pp'][:1500].max()),pp_min=float(100*r['pp'][:1500].min()),EE_l2_200_max=float(100*r['ee'][:198].max()),EE_l2_200_min=float(100*r['ee'][:198].min()))
        O['%s ton=%g'%(n,t)]=o; print(n,t,{k:np.round(v,1).tolist() for k,v in o.items()},flush=True); np.savez(HERE+'fb_%s_%g.npz'%(n,t),l=l,**{k:v for k,v in r.items()})
json.dump(O,open(HERE+'fb_fig1.json','w'),indent=1)
