"""critical c2, finite k, back-reaction, u response.
(1) c2_crit(k) from D_eff(k)=c2[k^2/g+3(H^2-H')]-3a^2 W0>0 (own evaluation) and the slow (free-streaming) limit, W0 -> W_inf = -(1/3)<D(eps w + q w^2/v)>
(2) arbitrary (random) initial data at a=1/3000, not only the adiabatic mode: growth of phi+psi and theta_u close to c2_crit (small solver of derive_action, c14=0)
(3) theta_u response near c2_crit: CLASS against independent_solver"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; F=CROOT; sys.path[:0]=[F+'/derive_action',F+'/class_tests']
from aboltz import *; from multiprocessing import Pool
T=np.load(F+'/derive_action/thermo.npz'); TH=(T['x'],np.log(T['kd']),np.log(T['cs'])); MBm=portal(.1); MAm=portal(0.)
def mk(m,c2,nq=32,**kw): return Cosmo(h=.6736,wb=.02237,wc=.12,mp=m,c2=c2,nq=nq,thermo=TH,**kw)
def crit(m,k,slow=False,n=600):
    A=np.exp(-np.linspace(0.,np.log(5000),n)); c=mk(m,0.); H2=[];W=[]
    for a in A:
        ep,v,w=c.disp(a); w0=-np.sum(c.w*c.D*ep*w)/3/a**4; wi=w0-np.sum(c.w*c.D*c.q*w*w/v)/3/a**4; H,dH=c.calH(a); H2.append(-3*dH); W.append(3*a*a*H100**2*(wi if slow else w0))   # g=1 here: 3(H^2-H') g is g-independent
    H2,W=np.array(H2),np.array(W); from scipy.optimize import brentq
    # D>0: c2 (k^2 + H2)/g > W for all a
    f=lambda c2:np.min(c2*(k*k+H2)/(1+1.5*c2)-W); r=brentq(f,1e-8,.2); i=np.argmin(r*(k*k+H2)/(1+1.5*r)-W); return r,1/A[i]-1
CR=2.4384937e-3
def growth(j):
    m,f,k,seed=j; c=mk([MBm.mean()] if m=='B' else [0.],CR*f if f else 0.,nq=10); M=Modes(c,k,ln=20,lg=8); rng=np.random.default_rng(seed); y=np.zeros(M.n)
    y[0]=rng.normal(); 
    for n in ('dc','db'): y[M.i[n]]=rng.normal()
    y[M.i['tb']]=k*rng.normal(); y[M.i['F']:M.i['F']+2]=rng.normal(size=2)
    for l in range(3): y[M.N(l)]=c.D*rng.normal()*rng.normal(size=c.D.size)       # every momentum bin independently
    xo=np.log(np.geomspace(1/2900.,1,80)); x,Y=M.run(1/3000.,1.,xo,rtol=1e-6,atol=1e-9,y0=y); o=M.obs(x,Y); s=x>np.log(1/1000.); return abs((o['phi']+o['psi'])[s]).max(),abs(o['thu'][s]).max()/k,abs((o['phi']+o['psi'])[-1])
if __name__=='__main__':
    print('(1) c2_crit(k) [z of the bound]; "slow": relics fully relaxed (sub-horizon, static); a mode is safe if c2 exceeds both')
    for n,m in (('B',MBm),('A',MAm)):
        for k in (0,1e-4,3e-4,1e-3,3e-3,1e-2): a,b=crit(m,k),crit(m,k,True); print('  %s k=%-6g instantaneous %.4e [%.0f]   slow %.4e [%.1f]'%(n,k,*a,*b))
    fs=(1.0001,1.05,1.25,4.); K=(1e-4,3e-4,1e-3,3e-3,1e-2,3e-2); S=range(6); J=[('B',f,k,s) for f in fs for k in K for s in S]+[('GR',0,k,s) for k in K for s in S]
    with Pool(24) as P: R=dict(zip(J,P.map(growth,J,chunksize=1)))
    print('(2) random initial data, median and max over 6 seeds of  max_z<1000 |phi+psi| (B) / same for GR massless;   max|theta_u|/k')
    for f in fs: print('  c2/crit=%-7g'%f,'  '.join('k=%g: %.2f %.2f th %.1f'%(k,np.median(r),max(r),max(R['B',f,k,s][1] for s in S)) for k in K for r in [[R['B',f,k,s][0]/R['GR',0,k,s][0] for s in S]]))
    from cmpl import *; z=np.load(F+'/independent_solver/out/nearcrit_B.npz'); ks=[k for k in z['k'] if k>=1e-4]
    E=[1e-4,1e-3,1e-2,.03,.1,.25]; p={**COS,**FIT,**B,'YHe':.2454,'output':'tCl','l_max_scalars':300,'k_output_values':','.join('%g'%k for k in ks)}
    R=run([(AE,{**p,'ae_c2':CR*(1+e)}) for e in E],24,6); print('(3) theta_u/k (CDM frame) at z=264: CLASS / nboltz   (z grid',z['z'],')')
    iz=np.argmin(abs(z['z']-264))
    for e,r in zip(E,R):
        ie=np.argmin(abs(z['eps']/e-1)); print('  eps=%-7g'%e,'  '.join('k=%g %+.3e/%+.3e'%(k,np.interp(-np.log(1+z['z'][iz]),np.log(r[f'p{i}_a']),r[f'p{i}_theta_ae_syn'])/k,z['thu_c'][ie,list(z['k']).index(k),iz]/k) for i,k in enumerate(ks)))
