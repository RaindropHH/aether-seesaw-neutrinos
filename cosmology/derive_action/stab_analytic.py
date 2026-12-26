"""Fast-mode stability: c14 theta''+... + D_eff theta=0, D_eff=c2[k^2/g+3(H^2-H')]-a^2W0/M^2 (metric back-reaction included). Critical c2(k)."""
from aboltz import *; from scipy.optimize import brentq
def crit(m,k,xs,**kw):
    def mn(c2):
        c=Cosmo(mp=m,c2=c2,nq=24,**kw); r=[]
        for x in xs:
            a=np.exp(x); dH=c.calH(a)[1]; r.append(c2*(k*k/c.g-3*dH)-3*a*a*H100**2*c.rel(a)[2])
        return np.array(r)
    f=lambda c2:(lambda r:r.min())(mn(c2)/np.exp(-2*xs)*1e0)
    # required c2 at each time by fixed point (weak dependence of background on c2)
    c2=1e-3
    for _ in range(30):
        c=Cosmo(mp=m,c2=c2,nq=24,**kw); need=[]
        for x in xs:
            a=np.exp(x); dH=c.calH(a)[1]; need.append(3*a*a*H100**2*c.rel(a)[2]/(k*k/c.g-3*dH))
        i=int(np.argmax(need)); new=need[i]
        if abs(new/c2-1)<1e-9: break
        c2=new
    return c2,np.exp(-xs[i])-1,c.calH(np.exp(xs[i]))[0]
xs=-np.linspace(np.log(30),np.log(5000),400)
if __name__=='__main__':
    for n,mu in (('A',0.),('B',.1)):
        m=portal(mu); print(n,"m' [meV]",m*1e3,'sum',m.sum())
        for k in (0,1e-4,3e-4,1e-3,2e-3,3e-3,5e-3,1e-2,.05): r=crit(m,k,xs); print(f'  k={k:<7g} c2_crit={r[0]:.4e} (z={r[1]:.0f}, calH={r[2]:.2e}/Mpc)')
    m=portal(.1)
    for kw in (dict(wc=.115),dict(wc=.125),dict(wb=.0218),dict(h=.72)): print(' B, k=0,',kw,'c2_crit=%.4e z=%.0f'%crit(m,0,xs,**kw)[:2])
