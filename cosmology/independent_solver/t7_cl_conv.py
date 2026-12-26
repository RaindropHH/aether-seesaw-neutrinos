from nb import *
b=np.load('out/cl_B_0.0026.npz')
for n,kw,r in (('3 channels, ln=40, lg=30',dict(ln=40,lg=30),{}),('c14=2e-7, mean mass',dict(c14=2e-7,mean=True),{})):
    c=cls(Model('B',m=MB,c2=2.6e-3,**kw),**r); print(n,'max |dC/C|: '+' '.join(f'{a}: l<30 {np.abs(c[a]/b[a]-1)[b["l"]<30].max():.0e}, l>=30 {np.abs(c[a]/b[a]-1)[b["l"]>=30].max():.0e};' for a in ('tt','ee','pp_limber')),flush=True)
