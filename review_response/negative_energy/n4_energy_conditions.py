"""Energy conditions of the relics alone and of the total; share of relics with E_-<0; adiabatic 'sound speed'; static gravitational response (Jeans scale).
Densities omega_i=Omega_i h^2 at the CMB+DESI best fits (fit_profiles/results.json, c2 at the bound). Own quadrature, 40001 momenta."""
import json,numpy as np; F=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology'
Pj=json.load(open(F+'/fit_profiles/results.json'))['fits']; K=8.617333262e-5; T0=(4/11)**(1/3)*(3.044/3)**.25*2.7255*K; og=2.4729793e-5; onu=og*7/8*(4/11)**(4/3)*3.044/3; d=.01
q=np.linspace(0,50,40001)[1:]; dq=q[1]-q[0]; f=1/(np.exp(q)+1); fp=-np.exp(-q)/(1+np.exp(-q))**2; nrm=7*np.pi**4/120; I=lambda y:y.sum()*dq/nrm*onu
def rel(ms,a):  # returns a^4 (rho,P), a^4 dP/dlna-related, response integrals, number share below p_F
    o=np.zeros(7)
    for m in ms/T0:
        M=a*m; b=d*q/2; R=np.sqrt(b*b+M*M); s=M*M/(R+b) if M>0 else 0*q; e=q-s; v=1+d*s/(2*R) if M>0 else 1+0*q; vp=-(d*d/4)*M*M*q/R**3 if M>0 else 0*q
        o+=[I(q*q*e*f),I(q**3*v*f)/3,I(q**3*(v-vp)*f)/3,I(-q*q*fp*e*e/v),I(-q**3*fp*e),(q*q*f)[q<M/np.sqrt(1+d)].sum()/(q*q*f).sum()/3,I(q*q*np.abs(e)*f)]
    return o
def zero(g,lo,hi):
    from scipy.optimize import brentq
    return brentq(g,lo,hi)
for nm,mu0 in(('B',.1),('A',0.)):
    pr=[r for r in Pj if r['data']=='CMB+desi' and r['nl']=='hm15' and r['model']==nm and r['coord']=='x=0.0001'][0]; h=pr['derived']['H0']/100; pr=pr['params']; wm=pr['omega_b']+pr['omega_cdm']
    ms=np.sqrt(d/2*(mu0+2.509e-3-np.array([0,7.388e-5,2.509e-3]))); r0=rel(ms,1.); c2={'B':2.47e-3,'A':2.80e-4}[nm]; g=1+1.5*c2; oL=g*h*h-wm-og-r0[0]
    print("%s: m'=%s meV, omega_b+omega_cdm=%.4f, h=%.4f; relics today: omega=%.3e (rho), %.3e (3P); -m'n part alone %.3e; omega_Lambda=%.4f"%(nm,np.round(1e3*ms,2),wm,h,r0[0],3*r0[1],-ms.sum()/T0*I(q*q*f),oL))
    z0=zero(lambda z:rel(ms,1/(1+z))[0],0.01,300); hasn=rel(ms,1.)[0]+rel(ms,1.)[1]<0; z1=zero(lambda z:sum(rel(ms,1/(1+z))[:2]),1e-4 if hasn else -.95,300); z3=zero(lambda z:rel(ms,1/(1+z))[0]+3*rel(ms,1/(1+z))[1],1e-4 if nm=='B' else -.95,300)
    print('   relics alone: rho<0 for z<%.2f, rho+3P<0 for z<%.2f, rho+P<0 for z<%.2f'%(z0,z3,z1))
    print('      z      share E<0   rho_nu/rho_massless  (rho+P)_nu/(4/3 rho_massless) | (rho+P)_nu/(rho+P)_tot  rho_nu/rho_tot | c_a^2=P\'/rho\' relics | k_J/(aH)')
    mn=(9,0); 
    for z in np.r_[1e4,3400,1100,300,100,z0,z3,z1,10,3,1,0,-.5,-.9,-.99]:
        a=1/(1+z); o=rel(ms,a); ot=o/a**4; RPn=ot[0]+ot[1]; RPt=wm/a**3+4/3*og/a**4+RPn; rt=wm/a**3+og/a**4+ot[0]+oL; ca=(5*ot[1]-ot[2])/(3*RPn); kJ=np.sqrt(max(0,1.5*a*a*(ot[3]+ot[4])))/(a*np.sqrt(rt/g))
        print('   %8.2f   %.3e   %9.4f   %9.4f   | %10.3e  %10.3e | %9.3g | %.3f'%(z,o[5],o[0]/(3*onu),(o[0]+o[1])/(4*onu),RPn/RPt,ot[0]/rt,ca,kJ))
    zz=np.r_[np.geomspace(1e6,1e-3,1500),-np.geomspace(1e-3,.9999,400)]; X=[]
    for z in zz: a=1/(1+z); o=rel(ms,a)/a**4; X.append([(o[0]+o[1])/(wm/a**3+4/3*og/a**4),o[0]/(wm/a**3+og/a**4+oL)])
    X=np.array(X); i,j=X.min(0).argmin(),0; print('   all z from 1e6 to a=1e4: smallest (rho+P)_nu/(rho+P)_rest = %.4f at z=%.3g, i.e. (rho+P)_tot >= %.4f x (rho+P)_rest > 0 ; smallest rho_nu/rho_rest = %.4f at z=%.3g'%(X[:,0].min(),zz[X[:,0].argmin()],1+X[:,0].min(),X[:,1].min(),zz[X[:,1].argmin()]))
    print('   local: a region with matter density contrast below %.4f today would have rho+P<0; with a -> infinity (rho+P)_nu/(rho+P)_m -> %.4f'%(-(1+X[np.argmin(abs(zz)),0]),-ms.sum()/T0*I(q*q*f)/wm))
