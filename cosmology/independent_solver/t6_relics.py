"""relic sector: (a) vs aboltz reference_modes.out (Derivation 2, sync gauge, its thermo.npz); (b) convergence; (c) finite c14; (d) 00 constraint, (e) naive ncdm for contrast"""
import nb; from nb import *; import re
from multiprocessing import Pool
OG0,ONU0=nb.OG,nb.ONU
def refcheck():
    nb.OG=2.4728e-5; nb.ONU=nb.OG*7/8*(4/11)**(4/3)*NEFF/3; M=Model('B',MB,.003,ob=.0223,oc=.1194,h=.68,nq=24,ln=40,lg=30,zre=7.); T=np.load('../derive_action/thermo.npz')
    M.tabs[1][:]=np.interp(M.xg,T['x'],np.log(T['kd'])); M.tabs[2][:]=np.exp(np.interp(M.xg,T['x'],np.log(T['cs'])))
    txt=open('../derive_action/reference_modes.out').read(); num=lambda s:[[float(v) for v in l.split()] for l in s.strip().split('\n') if re.match(r'^\s*\d',l)]
    z=np.array([1100,264,30,1,0.]); x=-np.log1p(z); b=M.back(x); R=np.array(num(txt.split('k=')[0])); print('(a) oL %.8f tau0 %.4f'%(M.oL,M.t0),' H err',np.abs(b['H']*(1+z)/R[:,1]-1).max(),'W0 err',np.abs(b['W0']*np.exp(4*x)/R[:,4]-1).max())
    for blk in txt.split('k=')[1:]:
        k=float(blk.split('/')[0]); r=np.array(num(blk.split('\n',1)[1])); d=gi(M.run(k,x,rtol=1e-9,atol=1e-10),k,M,x); al=d['tc']/k**2
        print('  k',k,'max rel err: eta %.0e dcS %.0e dbS %.0e phi %.0e psi %.0e thu_S(rel to max) %.0e'%(np.abs((d['phi']+d['H']*al)/r[:,1]-1).max(),np.abs(d['Dc']/r[:,2]-1).max(),np.abs(d['db_cdm']/r[:,3]-1).max(),np.abs(d['phi']/r[:,6]-1).max(),np.abs(d['psi']/r[:,7]-1).max(),np.abs(d['thu_c']-r[:,5]).max()/np.abs(r[:,5]).max()))
    nb.OG,nb.ONU=OG0,ONU0
KS=(1e-4,1e-3,3e-3,1e-2,.05,.2); X=-np.log1p(np.array([3400,1500,1100,800,264,100,30,10,3,1,0.3,0]))
def job(a):
    kwm,kwr,k=a; M=Model(**kwm); o=M.run(k,X,**kwr); return gi(o,k,M,X),M.nst
def table(base,vars_,p,title):
    print(title); jobs=[(m,r,k) for m,r in [base]+[v[1:] for v in vars_] for k in KS]; R=p.map(job,jobs,chunksize=1); n=len(KS); B0=R[:n]
    print('   k =',KS,'; max over z of |d(phi+psi)|/max|phi+psi| , |dDcb/Dcb| (z<=264) , |dthu|/max')
    for i,v in enumerate(vars_):
        r=R[n*(i+1):n*(i+2)]; f=lambda q:q['phi']+q['psi']; print('   %-26s'%v[0],' '.join('%.0e/%.0e/%.0e'%(np.abs(f(a[0])-f(b[0])).max()/np.abs(f(b[0])).max(),np.abs(a[0]['Dcb_cdm']/b[0]['Dcb_cdm']-1)[4:].max(),np.abs(a[0]['thu_c']-b[0]['thu_c']).max()/np.abs(b[0]['thu_c']).max()) for a,b in zip(r,B0)))
    return B0
if __name__=='__main__':
    refcheck()
    with Pool(10) as p:
        hi=dict(rtol=1e-9,atol=1e-10)
        for c2 in (2.6e-3,5e-3):
            b=dict(name='B',m=MB,c2=c2); 
            table(({**b,'nq':32,'ln':50,'lg':40},hi),[('default nq24 ln26 lg20 1e-8',b,{}),('rtol 1e-9',b,hi),('nq 10',{**b,'nq':10,'ln':50,'lg':40},hi),('nq 24',{**b,'nq':24,'ln':50,'lg':40},hi),('ln 26',{**b,'nq':32,'ln':26,'lg':40},hi),('ln 17',{**b,'nq':32,'ln':17,'lg':40},hi),('one mean mass',{**b,'mean':True},{}),('c14=2e-7',{**b,'c14':2e-7},{}),('c14=2e-6',{**b,'c14':2e-6},{}),('c14=2e-5',{**b,'c14':2e-5},{}),('naive (w=0) ncdm',{**b,'naive':True},{})],p,f'(b,c) B c2={c2}')
        a=dict(name='A',m=MA,c2=3e-4); table(({**a,'nq':32,'ln':50,'lg':40},hi),[('default',a,{}),('c14=2e-7',{**a,'c14':2e-7},{}),('c14=2e-8',{**a,'c14':2e-8},{})],p,'A c2=3e-4')
        r=p.map(job,[(dict(name='B',m=MB,c2=2.6e-3),dict(rtol=1e-9,atol=1e-10),k) for k in KS]); print('(d) 00 constraint residual (not used in evolution), max over z, B 2.6e-3:',['%.0e'%np.abs(q[0]['res00']).max() for q in r])
