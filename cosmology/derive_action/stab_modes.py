"""(1) finite c14: eigenvalues of the full coupled linear system -> fast khronon pair vs -D_eff/c14. (2) time evolution near/below critical c2."""
import sys,time; from aboltz import *; from multiprocessing import Pool
T=np.load(HERE+'/thermo.npz'); th=(T['x'],np.log(T['kd']),np.log(T['cs'])); mB=[np.mean(portal(.1))]
def C(c2,nq=12): return Cosmo(mp=mB,c2=c2,nq=nq,thermo=th)
from stab_analytic import crit,xs
def eig():
    print('(1) full-system eigenvalues, c14=2e-7, z=264, B: fast pair lambda^2 c14 vs -D_eff [Mpc^-2]')
    a=1/265.
    for c2 in (1e-3,2.2e-3,3e-3):
        for k in (1e-4,1e-3,5e-3):
            c=C(c2); m=Modes(c,k,c14=2e-7,ln=8,lg=4); c.thermo=(th[0],th[1]*0-60,th[2]*0-60); o=m.rows(np.log(a)); M_=m.A(np.log(a))*o['H']; ev=np.linalg.eigvals(M_); l=ev[np.argmax(abs(ev))]
            De=c2*(k*k/c.g-3*o['dH'])-o['K']*o['W0']; print(f'   c2={c2:g} k={k:g}: lambda={l:.3e}  c14*lambda^2={2e-7*(l*l).real:+.4e}  -D_eff={-De:+.4e}   |lambda|/calH={abs(l)/o["H"]:.0f}',flush=True)
xo=np.log(np.geomspace(1e-4,1,120))
def job(j):
    kind,k,f,c14=j; cc=CR; t0=time.time(); c=C(f if kind=='abs' else cc*f) if kind!='gr' else Cosmo(mp=[0.],c2=0,nq=12,thermo=th)
    m=Modes(c,k,c14=c14,ln=24); a0=min(1e-6,5e-9/k)
    try: x,y=m.run(a0,1.,xo,rtol=1e-6,atol=1e-10,method='Radau' if c14 else 'BDF')
    except Exception as e: return j,None,str(e)
    return j,m.obs(x,y),time.time()-t0
CR=crit(mB,0,xs,)[0]
def grow(j):
    k,f=j; c=C(CR*f); m=Modes(c,k,c14=2e-7,ln=16,lg=6); g=lambda a:c.calH(a)
    # start on the adiabatic c14=0 solution at a1 and follow until the khronon has grown by <= e^40
    a1=1/900.; m0=Modes(c,k,c14=0.,ln=16,lg=6)
    rng=np.random.default_rng(0); y=rng.normal(size=m.n)*1e-3; y[0]=1
    X=np.linspace(np.log(a1),np.log(1/30.),4000); De=np.array([-(lambda o:c.c2*(k*k/c.g-3*o['dH'])-o['K']*o['W0'])(dict(dH=c.calH(np.exp(x))[1],K=3*np.exp(2*x)*H100**2,W0=c.rel(np.exp(x))[2])) for x in X]); H=np.array([g(np.exp(x))[0] for x in X]); r=np.sqrt(np.maximum(De,0)/2e-7)/H
    tot=np.sum(r)*(X[1]-X[0]); cum=np.cumsum(r)*(X[1]-X[0]); 
    if tot<12: return k,f,tot,None,None
    i,l=np.searchsorted(cum,[tot*.4,min(tot*.4+18,tot*.95)]); x,y=m.run(np.exp(X[i]),np.exp(X[l]),[X[(i+l)//2],X[l]],y0=y,rtol=1e-6,atol=1e-12,method='Radau')
    u=np.log(abs(y[m.i['u']])); return k,f,tot,u[1]-u[0],cum[l]-cum[(i+l)//2]-(X[l]-X[(i+l)//2])
if __name__=='__main__':
    eig(); print('critical c2 (k=0, mean mass) =',CR)
    fs=[1.0002,1.01,1.05,1.25,2.,4.]; ks=[2e-4,1e-3,2e-3,5e-3,2e-2]
    J=[('f',k,f,0.) for k in ks for f in fs]+[('gr',k,1,0.) for k in ks]+[('f',k,1.01,2e-7) for k in (2e-4,1e-3)]
    with Pool(6) as P: R={j:(o,t) for j,o,t in P.imap_unordered(job,J)}
    with Pool(6) as P:
        print('(3) below critical: total WKB e-folds over 30<z<900 at c14=2e-7; numerical ln growth of theta_u in full system vs WKB (rate-friction) on a sub-interval')
        for k,f,t,u,w in P.map(grow,[(k,f) for k in (2e-4,1e-3,5e-3) for f in (.5,.7,.9,.97)],chunksize=1): print(f'  k={k:g} c2/crit={f}: total e-folds {t:.0f}'+('' if u is None else f'; numeric {u:.2f} vs WKB {w:.2f}'),flush=True)
    import pickle; pickle.dump(R,open('stab_modes.pkl','wb')); a=np.exp(xo); iz=np.argmin(abs(a-1/265.))
    print('(2) theta_u: peak of |theta_u/(h\'/2)| for a in [1e-3,1e-1]; rel. change of psi+phi and delta_c vs the c2=4*crit run and vs GR massless')
    for (kd,k,f,c14),(o,t) in sorted(R.items(),key=lambda z:(z[0][3],z[0][1],z[0][2],z[0][0])):
        if kd=='gr': continue
        if o is None: print(k,f,c14,'failed',t); continue
        s=(a>1e-3)&(a<.1); r=o['thu']/(o['hp']/2); g_=R[('gr',k,1,0.)][0]; W=(o['phi']+o['psi'])/(g_['phi']+g_['psi'])
        print(f'  k={k:<6g} c2/crit={f:<7g} c14={c14:g}: theta_u/(h\'/2): z=264 {r[iz]:+.3f}, max|.|={abs(r[s]).max():.3g};  Weyl/GR z=1100 {np.interp(np.log(1/1101),xo,W):.4f} z=264 {W[iz]:.4f} z=30 {np.interp(np.log(1/31),xo,W):.4f} z=0 {W[-1]:.4f}; delta_c/GR z=0 {o["dcS"][-1]/g_["dcS"][-1]:.4f}')
