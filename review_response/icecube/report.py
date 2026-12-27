"""Tables from the scans: c_crit and Lambda"""
import numpy as np,os,sys,ast
from lam import Lmax,cpred
H=os.path.dirname(os.path.abspath(__file__))
def cross(c,b,l):
    if b[-1]<l: return np.inf if np.max(b)<l else np.nan
    i=np.where(b<l)[0]; 
    if len(i)==0: return c[0]
    i=i[-1]; return np.exp(np.interp(l,b[i:i+2],np.log(c[i:i+2])))
def table(n):
    z=np.load(H+'/'+n); XG=z['XG']; print('\n=====',n,' source x =',' '.join('%.2f'%x for x in XG)); out={}
    for j,q in enumerate(z['cfg']):
        q=ast.literal_eval(q.replace('np.float64','')) if 'np.' not in q else eval(q,{'np':np}); C=z['C'][j]; r={}
        for nm,A,l in (('BF10',z['lnBF'],np.log(10)),('BF3',z['lnBF'],np.log(3.)),('BF31.6',z['lnBF'],np.log(31.6)),('M95',z['TS'],5.99),('M95s',z['TSs'],5.99)): r[nm]=np.array([cross(C,A[j,i],l) for i in range(len(XG))])
        o,k,d,rr,kap,sg,_=q; lab='%s %s delta=%.0e %s sign c %s'%(o,k,d,'r=%g'%rr if kap is None else 'counterterm, r(100 TeV)=%.2f'%(1-kap/14.596),'+' if sg>0 else '-'); out[lab]=r; print(lab)
        for nm in r: print('    %-7s'%nm,' '.join('%8.1e'%c for c in r[nm]),'  weakest %.1e'%r[nm].max())
        print('    maximum ln BF per x:',' '.join('%.1f'%b for b in z['lnBF'][j].max(1)))
    return out,XG
if __name__=='__main__':
    for n in sys.argv[1:]: table(n)
