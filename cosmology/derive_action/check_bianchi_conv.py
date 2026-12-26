from check_numeric import *
rg=np.random.default_rng(1); c=cos(); c.thermo=(np.array([-30.,0.]),np.array([-60.,-60.]),np.array([-60.,-60.]))
for k,a in ((.1,1.),(.1,.1),(1e-2,1/262.),(1e-3,1/262.)):
    m=Modes(c,k,ln=6,lg=6); y=rg.normal(size=m.n); print(f'k={k} a={a:.4f}',' '.join('e=%.0e: tl %.1e tr %.1e;'%((e,)+residuals(m,np.log(a),y,e)) for e in (1e-3,3e-4,1e-4,3e-5,1e-5)))
