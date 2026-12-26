import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json,glob,collections
O=collections.defaultdict(list)
for f in sorted(glob.glob(CROOT+'/referee_numbers/out/*.json')):
    r=json.load(open(f)); r['v']=r['chi2_smooth']-r['nuis_polish_gain']; r['vs']=r['chi2_stock']-r['nuis_polish_gain']; O[r['data'],r['model']].append(r)
tot=sum(r['ncls'] for v in O.values() for r in v); bad=sum(r['bad'] for v in O.values() for r in v); print('CLASS runs in BOBYQA',tot,'bad',bad)
S={}
for (d,m),v in O.items():
    b=min(v,key=lambda r:r['v']); S.setdefault(d,{})[m]=b
    print(f"{d:14s}{m:9s} best smooth {b['v']:.3f} stock {b['vs']:.3f}  all seeds {[round(r['v'],3) for r in v]} c2 {b['params'].get('ae_c2',b['derived'].get('ae_c2',0))*1e3:.2f} tau {b['params']['tau_reio']:.4f}",{k.split('.')[-1][:9]:round(x,2) for k,x in b['chi2'].items()})
json.dump({d:{m:dict(smooth=b['v'],stock=b['vs'],params=b['params'],nuis=b['nuis'],chi2=b['chi2']) for m,b in s.items()} for d,s in S.items()},open(CROOT+'/referee_numbers/summary.json','w'),indent=1)
for d,s in S.items():
    if 'massless' in s: print(d,{f'{a}-{b}':(round(s[a]['v']-s[b]['v'],2),'stock',round(s[a]['vs']-s[b]['vs'],2)) for a,b in(('c2','massless'),('B','massless'),('B','c2'),('m06','massless')) if a in s and b in s})
