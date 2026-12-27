"""Old against new for every number of gravity_leakage.tex that uses the SM inputs or the reduced Planck mass. Reads rerun/*/gl/... outputs."""
import re,os
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/rerun/'
V=['old_2.4e18','old_2.4353e18','BUT_2.4353e18','HZ_2.4353e18','HZ_2.4e18']
T={v:open(W+v+'/gl/fast_mode/tables_fm.out').read().splitlines() for v in V}; R={v:open(W+v+'/gl/calc_hidden/rge.out').read() for v in V}
print('columns:',V)
def block(t,L): i=t.index('Lambda=%s '%L); return t[i:].split('leading log')[0]
print('== transfer factors S,F,V')
for L in ('1e+10','1e+11'):
    for k in ('numt_nm','e_gam','nue_e'):
        r=[re.search(k+r'\s+S:(\S+) F:(\S+) V:(\S+)',block(R[v],L)).groups() for v in V]
        print(L,'%-8s'%k,' | '.join(' '.join(x) for x in r))
    r=[float(re.search(r'16pi\^2 = (\S+) ;',block(R[v],L)).group(1)) for v in V]; s=[float(re.search(r'numt_nm\s+S:(\S+)',block(R[v],L)).group(1)) for v in V]
    print(L,'Int Ytau^2',r,' factor numt/Int',['%.4f'%(a/b) for a,b in zip(s,r)])
print('== tables, line by line, only lines whose numbers change by more than 0.3%')
num=re.compile(r'[-+]?\d\.\d+e[-+]\d+')
for i,l in enumerate(T[V[0]]):
    if 'xi=0.17' in l or 'xi=1.00' in l: continue
    a=[[float(x) for x in num.findall(T[v][i])] for v in V]
    if not a[0] or any(len(x)!=len(a[0]) for x in a): continue
    if max(abs(y/x-1) if x else 0 for b in a[1:] for x,y in zip(a[0],b))<.003: continue
    print(l[:26].strip()); 
    for v,b in zip(V,a): print('    %-14s'%v,' '.join('%.3g'%x for x in b))
