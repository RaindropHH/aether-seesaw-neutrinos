"""Solar-system, pulsar, Cherenkov, GW170817 checks for c13=0. Formulas: Gupta et al. 2104.04596 eqs (10)-(14),(80),(85),(89) with c_sigma=0, c_omega=2c1, c_a=c14, c_theta=3c2."""
import numpy as np
def a12(c14,c2): return -4*c14, c14*(c14*(1+2*c2)-c2)/((2-c14)*c2)
def sens(a1,a2,cw,C): return 5/21*C*(-3*a1+2*a2)+5/252252/a1*(573*a1**3+a1**2*(67669-764*a2)+96416*a2**2+68*a1*a2*(-2632+9*a2))*C**2 \
  +1/(1801079280*cw*a1**2)*((4*a1)**2*(8+a1)*(36773030*a1**2-39543679*a1*a2+11403314*a2**2)+cw*(-1970100*a1**5+13995878400*a2**3+640*a1*a2**2*(-49528371+345040*a2)+5*a1**4*(-19596941+788040*a2)+a1**3*(-2699192440+440184934*a2-5974000*a2**2)+16*a1**2*a2*(1294533212-29152855*a2+212350*a2**2)))*C**3
print('c14     c2       c1       alpha1     alpha2     s0^2    s1^2   sigma(NS,C=.17)  /triple 2sig(4.1e-6)')
for c14 in (2e-7,3e-9):
    for c2 in (2.47e-3,2.8e-4):
        for c1 in (c14,1e-5,1e-3,c2):
            a1,a2=a12(c14,c2); s0=c2*(2-c14)/(c14*(2+3*c2)); print('%.0e  %.2e  %.2e  %.2e  %.3e  %.3g  %.3g   %.2e   %.3f'%(c14,c2,c1,a1,a2,s0,c1/c14,sens(a1,a2,2*c1,.17),abs(sens(a1,a2,2*c1,.17))/4.1e-6))
print('fine-tuned branch alpha2=0: c14=c2/(1+2c2) for c2=2.47e-3 -> alpha1=%.2e (limit 1e-4): excluded'%(-4*2.47e-3/(1+2*2.47e-3)))
print('GW170817: -3e-15<cT-1<7e-16 with cT^2=1/(1-c13): %.0e < c13 < %.1e'%(-6e-15,1.4e-15))
print('khronon 1PN g00,g0i independent of c2 as c14->0; G_N/G-1=c14/2')
