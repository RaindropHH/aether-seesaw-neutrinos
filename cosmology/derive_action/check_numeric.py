"""c2>0, benchmark-B relics: (a) Bianchi: trace+traceless hold for random states; fails if relic source is dropped. (b) S<->N gauge check. (c) c14->0. (d) one mean channel vs three."""
import sys,time; from aboltz import *; from multiprocessing import Pool
T=np.load(HERE+'/thermo.npz'); th=(T['x'],np.log(T['kd']),np.log(T['cs'])); mB=portal(.1); xo=np.log(np.geomspace(1e-4,1,60))
def cos(c2=.003,nq=12,m=mB,**k): return Cosmo(mp=m,c2=c2,nq=nq,thermo=th,**k)
def bian():
    rg=np.random.default_rng(1); c=cos()
    c.thermo=(np.array([-30.,0.]),np.array([-60.,-60.]),np.array([-60.,-60.]))
    for lab,kw in (('full equations',{}),('relic force on u dropped (R=0)',dict(relicR=False)),('w source in Boltzmann dropped',dict(wsrc=False))):
        r=[]
        for k in (1e-3,1e-2,.1):
            for a in (1e-5,1/262.,.1,1.):
                m=Modes(c,k,**kw,ln=6,lg=6); y=rg.normal(size=m.n)*np.exp(-0*0); r.append(residuals(m,np.log(a),y))
        r=np.array(r); print(f'(a) Bianchi, random states, 12 (k,a) points, {lab}: max rel. residual traceless {r[:,0].max():.1e}, trace {r[:,1].max():.1e}',flush=True)
def job(j):
    kind,k,c2=j; t0=time.time(); a0=min(1e-6,5e-10/k*10)
    if kind=='mean': c=cos(c2,m=[np.mean(mB)])
    elif kind=='nq': c=cos(c2,nq=18)
    else: c=cos(c2)
    if kind=='N':
        ms=Modes(c,k,'S'); mn=Modes(c,k,'N'); a1=3e-5; x,y=ms.run(a0,a1,xout=[np.log(a1)],rtol=1e-8,atol=1e-13); y0=s_to_n(ms,mn,np.log(a1),y[:,-1]); x,y=mn.run(a1,1.,xo,rtol=1e-7,atol=1e-11,y0=y0); m=mn
    elif kind.startswith('c14'): m=Modes(c,k,'S',c14=float(kind[3:])); x,y=m.run(a0,1.,xo,method='Radau',rtol=1e-5,atol=1e-9)
    else: m=Modes(c,k,'S'); x,y=m.run(a0,1.,xo,rtol=1e-7,atol=1e-11)
    return j,m.obs(x,y),time.time()-t0
if __name__=='__main__':
    bian()
    J=[(n,k,c2) for k in (1e-3,1e-2,.05) for c2 in (.003,.03) for n in ('S','N','c142e-7','c142e-5','mean','nq')]
    J=[j for j in J if not (j[2]==.03 and j[0] in('mean','nq'))]
    with Pool(6) as P: R={j:(o,t) for j,o,t in P.imap_unordered(job,J[::-1])}
    for (n,k,c2),(o,t) in sorted(R.items()):
        if n=='S': continue
        r=R[('S',k,c2)][0]; s='  '.join(f'{q}:{np.max(abs(o[q]-r[q]))/np.max(abs(r[q])):.1e}' for q in ('phi','psi','thuN','dcS'))
        print(f'{n:8s} k={k:g} c2={c2:g}: max|diff|/max vs sync c14=0:  {s}  ({t:.0f}s)')
