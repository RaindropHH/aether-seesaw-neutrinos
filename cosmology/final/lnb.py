import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json
r=json.load(open(CROOT+'/fit_posteriors/results.json'))['lnB_vs_massless_c2_0']
def f(d,a,b): 
    x=r[d]; return x[a]-x[b] if a in x and b in x else float('nan')
print(list(r))
for d in r:
    print('%-26s B-c2 flat %.2f log1e-4 %.2f log1e-6 %.2f | B-(m06+c2) flat %.2f log %.2f | B-m06: flat[crit] %.2f pinned %.2f logexcl %.2f| m06+c2-(c2) flat %.2f log %.2f | m06 %.2f pinned %.2f'%(d,f(d,'B flat[0,0.013], c2<crit excluded','massless+c2 flat[0,0.013]'),f(d,'B log[0.0001,0.013], c2<crit excluded','massless+c2 log[0.0001,0.013]'),f(d,'B log[1e-06,0.013], c2<crit excluded','massless+c2 log[1e-06,0.013]'),
     f(d,'B flat[0,0.013], c2<crit excluded','m06+c2 flat[0,0.013]'),f(d,'B log[0.0001,0.013], c2<crit excluded','m06+c2 log[0.0001,0.013]'),f(d,'B flat[crit,0.013]','m06 (c2=0)'),f(d,'B with c2 pinned to crit (no free parameter)','m06 (c2=0)'),f(d,'B log[0.0001,0.013], c2<crit excluded','m06 (c2=0)'),
     f(d,'m06+c2 flat[0,0.013]','massless+c2 flat[0,0.013]'),f(d,'m06+c2 log[0.0001,0.013]','massless+c2 log[0.0001,0.013]'),r[d].get('m06 (c2=0)',9),r[d].get('B with c2 pinned to crit (no free parameter)',9)))
