from nb import *; import time
A=np.empty(36);b=np.empty(6);c=np.empty(6); L.rktable(P(A),P(b),P(c)); A=A.reshape(6,6); B=A[5]
print('row sums',np.abs(A.sum(1)-c).max(),'orders',B.sum()-1,B@c-.5,B@c**2-1/3,B@A@c-1/6,B@c**3-.25,(B*c)@A@c-1/8,B@A@c**2-1/12,B@A@A@c-1/24,'emb',b.sum()-1,b@c-.5,b@c**2-1/3,b@A@c-1/6)
G=Model(); print('OG',OG,'t0',G.t0,'class',REF['bg_tau'][-1],'zre',G.zre,float(REF['z_reio']),'H err',np.abs(np.exp(np.interp(np.log1p(REF['bg_z']),-G.xg[::-1],np.log(G.b['H']*np.exp(-G.xg))[::-1]))/REF['bg_H']-1).max(), 'rr',np.abs(G.rr).max())
B_=Model('B',MB,3e-3); print('B oL',B_.oL,'crit',B_.c2crit(),Model('A',MA,1e-3).c2crit(),'marg',B_.marg)
for m in (G,Model('g',c2=.01),B_,Model('B',MB,3e-3,c14=2e-7)):
    for k in (1e-4,.05): print('selftest',m.name,k,[f'{L.selftest(C.byref(m.c),cd(k),m.lg,m.ln,cd(x),cd(g),0):.1e}' for x in (-12.,-7.,-1.) for g in (1e-4,.1)])
from scipy.interpolate import interp1d
for i,k in enumerate(KT):
    t=REF[f'pt{i}_tau [Mpc]']; a=REF[f'pt{i}_a']; s=(a>1e-5)&(a<.9999); x=np.log(a[s])[::max(1,s.sum()//400)]; t1=time.time(); o=G.run(k,x); t1=time.time()-t1; d=gi(o,k,G,x); tt=x
    f=lambda n:REF[f'pt{i}_{n}'][s][::max(1,s.sum()//400)]; e=lambda q,n,z=1.:np.abs(q-z*f(n)).max()/np.abs(f(n)).max()
    print(f'k={k:g} steps {G.nst} {t1:.2f}s  phi {e(d["phi"],"phi"):.1e} psi {e(d["psi"],"psi"):.1e} dc {np.abs(d["dc"]/f("delta_cdm")-1).max():.1e} tb {e(d["tb"],"theta_b"):.1e} dg {e(d["F0"],"delta_g"):.1e} dnu {e(-d["drn"]*0+d["drn"]/(3*ONU)*np.exp(4*x),"delta_ur"):.1e} phi(z=0) {d["phi"][-1]/f("phi")[-1]-1:+.1e} res00 {np.abs(d["res00"]).max():.1e}')
