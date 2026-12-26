"""Maximum growth of transverse modes. The scan a3 starts from a smooth seed at z=3000, which phase-mixes away before a late unstable epoch: it UNDERESTIMATES growth. Here:
(1) WKB: gamma=s k from  c2 X + c1 k^2 + c14 s^2 k^2 = K W(s), W(s)=W0-sum w q D w^2/(v a^4) * <(1-mu^2)/2 mu^2 v^2/(s^2+mu^2 v^2)>; N(k)=int gamma dtau over k>H.
(2) check against the full equations (vecmod.run, metric included) started at several redshifts, seed 'boost'.
(3) smallest c1 for which max_k N < 1 (and < 7), for each c2."""
from vecmod import *; from aefit import c2crit; from multiprocessing import Pool; import json
xs=-np.linspace(1e-4,np.log(4000),500); dx=xs[0]-xs[1]; SG=np.r_[0,np.geomspace(1e-4,30,500)]
xm,wm=np.polynomial.legendre.leggauss(600); xm=.5*(1+xm); wm=.5*wm
def table(b,cosm=BF):
    c=cosmo(b,.0025,nq=32,c=cosm); r=[]
    for x in xs:
        a=np.exp(x); ep,v,w,H,X,K,W0,Wi=coef(c,a); A=-c.w*c.q*c.D*w*w/v/a**4
        ang=np.array([(wm*(1-xm**2)/2*(xm*vv)**2/((SG[1:,None])**2+(xm*vv)**2)).sum(1)*1. for vv in np.unique(v.round(14))]) if False else np.array([((1-xm**2)/2*(xm*vv)**2/(SG[1:,None]**2+(xm*vv)**2)*wm).sum(1) for vv in v])
        r.append((H*np.sqrt(c.g),X*c.g,K*W0,np.r_[A.sum()/3,A@ang]*K))          # g-free H; per c2 rescale with g=1+1.5c2
    return r
TB={}
def N(b,c2,c1,ks,c14=0.,kmin=1.,full=False):
    if b not in TB: TB[b]=table(b)
    g=1+1.5*c2; out=[]
    for k in ks:
        S=0; ze=[]
        for x,(H,X,KW0,KD) in zip(xs,TB[b]):
            H1=H/np.sqrt(g)
            if k<kmin*H1: continue
            f=KW0+KD-c2*X/g-c1*k*k-c14*SG**2*k*k
            if KW0-c2*X/g-c1*k*k>0: s=SG[-1]
            elif f[0]<=0: continue
            else: j=np.argmax(f<0); s=SG[j-1]+(SG[j]-SG[j-1])*f[j-1]/(f[j-1]-f[j])
            S+=s*k/H1*dx; ze.append(np.exp(-x)-1)
        out.append((S,min(ze) if ze else np.nan,max(ze) if ze else np.nan) if full else S)
    return np.array(out)
def sim(j):
    b,c2,k,c1,z0,seed=j; r=run(cosmo(b,c2,nq=12),k,c1,a0=1/(1+z0),seed=seed); return np.log(r[0])
if __name__=='__main__':
    KS=np.geomspace(3e-4,3,60); R={}
    for b in 'BA':
        cc=c2crit(BF['wb'],BF['wc'],.1 if b=='B' else 0.,N_ncdm=1 if b=='B' else 3); print('\n%s c2_crit(khronon)=%.4e.  e-folds N (WKB, k>H), c1=0, k=.01,.03,.1,.3,1 [unstable z range at k=1]'%(b,cc))
        W=[c2crit(BF['wb'],BF['wc'],.1 if b=='B' else 0.,N_ncdm=1 if b=='B' else 3)*f for f in (1.0001,1.05,1.1,1.15,1.2,1.25,1.3,1.35,1.4,1.45)]
        for c2 in W:
            n=N(b,c2,0.,[.01,.03,.1,.3,1.],full=True); print('  x=%.4g c2=%.4e '%(c2/cc-1,c2),' '.join('%8.3g'%v for v in n[:,0]),' z %.1f-%.1f'%tuple(n[-1,1:]))
        print('  smallest c1 with max_k N<1, <7 (c14=0); in brackets k of the maximum;  also at c1=c14=2e-7 (luminal): max_k N, k')
        for c2 in W+[3e-3 if b=='B' else 4e-4,5e-3]:
            o=[]
            for t in (1.,7.):
                lo,hi=1e-10,1e-1
                if N(b,c2,lo,KS).max()<t: o.append((0,np.nan)); continue
                for _ in range(22):
                    m=np.sqrt(lo*hi); n=N(b,c2,m,KS)
                    if n.max()<t: hi=m
                    else: lo=m; km=KS[n.argmax()]
                o.append((hi,km))
            n=N(b,c2,2e-7,KS,c14=2e-7); print('  x=%.4g c2=%.4e  c1(N<1)=%.2e [k=%.2g]  c1/c2=%.3g   c1(N<7)=%.2e [k=%.2g]   luminal c1=2e-7: N=%.3g at k=%.2g'%(c2/cc-1,c2,*o[0],o[0][0]/c2,*o[1],n.max(),KS[n.argmax()]),flush=True); R[f'{b} {c2:.5e}']=dict(c1_N1=o[0],c1_N7=o[1],luminal=(float(n.max()),float(KS[n.argmax()])))
    json.dump(R,open('out/a5_wkb.json','w'),default=float,indent=1)
    print('\n(2) full equations: max over start z of ln(norm growth); WKB N in brackets')
    J=[(b,c2,k,c1) for b,c2,k,c1 in (('B',2.4706e-3,.01,2e-7),('B',2.4706e-3,.01,1e-4),('B',2.4706e-3,.004,1e-4),('B',2.4706e-3,.01,2.47e-3),('B',2.8e-3,.03,0.),('B',2.8e-3,.03,2e-7),('B',2.8e-3,.03,1e-5),('B',3.09e-3,.05,0.),('B',3.09e-3,.05,2e-7),('B',3.3e-3,.1,0.),('B',3.6e-3,.1,0.),('A',2.8031e-4,.004,1e-5),('A',2.8031e-4,.01,1e-5),('A',3e-4,.03,0.),('A',3.3e-4,.05,0.),('A',3.7e-4,.05,0.))]; Z=(3000,1000,400,150,60,25,10,4)
    with Pool(5) as P: S=P.map(sim,[(*j,z,'boost') for j in J for z in Z],chunksize=1)
    for i,j in enumerate(J): r=S[i*len(Z):(i+1)*len(Z)]; print('  %s c2=%.4e k=%g c1=%g : %.2f (start z=%d) [%.2f]'%(*j,max(r),Z[int(np.argmax(r))],N(j[0],j[1],j[3],[j[2]])[0]),flush=True)
