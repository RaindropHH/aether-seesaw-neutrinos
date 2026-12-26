"""prints LaTeX rows for benchmark_b_fit.tex from ../final/final_numbers.json"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json
d=json.load(open(CROOT+'/final/final_numbers.json')); M=d['main_table']['data']; V=d['likelihood_variants']['data']
s=lambda x,n=2:('$%+.*f$'%(n,x+0.)) if x is not None else '--'
print(list(M))
def row(n,e):
    c=e['chi2']; m=c['massless']['chi2']; g=lambda k:c[k]['chi2']-m if k in c else None; q=lambda k:' (%.1f)'%(1e3*c[k]['c2'])
    return ' & '.join([n,'%.2f'%m,s(g('m06')),s(g('m06+c2'))+q('m06+c2'),s(g('c2'))+q('c2'),s(g('B')),s(g('A bound')),s(c['B']['chi2']-c['c2']['chi2']),s(c['B']['chi2']-c['m06+c2']['chi2']),s(c['B']['chi2']-c['m06']['chi2'])])+r'\\'
for k,e in M.items(): print(row(k,e))
print(row('P-ACT-L alone',V['pact-sr2-act']))
for nm in ('chi2_split_CMB+DESI','chi2_split_P-ACT-L+DESI'):
    D=d[nm]['data']; r=D['GR massless']; print(list(r))
    for m in D: print(m,' & '.join([s(D[m][k]-r[k]) for k in r]+[s(sum(D[m].values())-sum(r.values()))]))
