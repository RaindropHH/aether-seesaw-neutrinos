"""H1,H2,H3 of 2005.14705 (Omega_b h2=.0226, Omega_c h2=.112, H0=70, massless nu). The paper's TEXT gives: low-l TT suppressed up to 16%; lensing potential enhanced 12% (H1), ~90% (H2), ~75% (H3)."""
import indep2 as I,numpy as np
def r(j):
    n,c,e,t=j; p=[I.thetaMC(70.,.0226,.112,c,e),.0226,.112,np.log(21.),.96,.09,1.]; o=I.camb(p,c,e,t); return n,t,o
J=[('LCDM',1e-10,1e-10,1e-2)]+[(n,c,e,t) for n,c,e in(('H1',.004,.01),('H2',.04,.01),('H3',.004,.1)) for t in (1e-8,1e-3,1e-2)]
R=I.ThreadPool(3).map(r,J); g=R[0][2]
for n,t,o in R[1:]: a=100*(o['tt'][2:30]/g['tt'][2:30]-1); b=100*(o['pp'][2:1000]/g['pp'][2:1000]-1); print(n,'ton %.0e'%t,'H0 %.2f'%o['H0'],'low-l TT: most negative %.1f%%'%a.min(),'lensing: max %.1f%%'%b.max())
