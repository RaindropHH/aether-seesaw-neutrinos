"""Independent check of S production rates, the T_RH table and the thermal nu->S mixing. GeV. Closed forms instead of spinor numerics."""
import numpy as np
from math import pi,factorial
from scipy.special import zeta
from scipy.integrate import quad
M=2.435323e18; gs=106.75; h1=np.sqrt(pi**2*gs/90)/M; dN=(10.75/gs)**(4/3); z3=1.2020569; req=2*7/8*pi**2/30; neq=2*.75*z3/pi**2
print('Delta N_eff per S %.4f, two %.4f, three %.4f'%(dN,2*dN,3*dN))
F=lambda n:factorial(n)*zeta(n+1)*(1-2.**-n); B=lambda n:factorial(n)*zeta(n+1)     # int x^n/(e^x+-1)
# dim 6 C/L^2 (Sb g S)(psib g psi), both left handed, psi(1) psib(2)->S(3) Sb(4): |M|^2 = 16 (p1.p4)(p2.p3) C^2/L^4 = 4u^2 -> angular mean 4/3 s^2
# scalar current i(phi* d phi - ..): |M|^2=(k1-k2).J.. = s^2 (1-c^2) -> mean 2/3 s^2
# dim 8 C/L^4 T.T : mean |M|^2=(1/5) A_in A_out s^4, A from widths of a spin-2 field with -(1/L)hT: Weyl 1/4, vector pair 2 (helicity sum), complex scalar 1/6
def rate(a,n,I,N):  # <|M|^2>=a s^n ; s=2E1E2(1-c), <(1-c)^n>=2^n/(n+1); 2->2 massless phase space 1/8pi; d3p/((2pi)^3 2E)=E dE/4pi^2
    k=a*4.**n/(n+1)/(8*pi)*N/(4*pi**2)**2; return k*I(n+1)**2, 2*k*I(n+1)*I(n+2)      # events, energy into S+Sb
d6=rate(4/3,2,F,45); d6H=rate(2/3,2,B,2); A=1/4/5
d8=np.sum([rate(A/4,4,F,45),rate(A*2,4,B,12/2),rate(A/6,4,B,2)],0); gr=np.sum([rate(A/4,2,F,45),rate(A*2,2,B,12/2),rate(A/6,2,B,2)],0)
print('events/T^8, energy/T^9: dim6 fermions %.4f %.3f ; Higgs current %.5f %.4f ; graviton %.3e %.3e ; dim 8 events/T^12 %.2f energy/T^13 %.1f'%(*d6,*d6H,*gr,*d8))
def TRH(Q,m,L,n,C=1.,lim=.05,NS=3): k=Q*C*C/L**(2*n)/(h1*req); return (np.arctanh(lim/(NS*dN))*m/k)**(1/m)
print('T_RH for Delta N=.05, three S, instant reheating:  Lambda | dim6 C=1 | dim6 C=1/16pi^2 | dim8 C=1 | dim6 C=1 one Weyl field | dim6 C=1/16pi2, one S-only (three S) ')
for L in(1e9,1e10,2e10,5e10,1e12): print('  %.0e  %.2e  %.2e  %.2e  %.2e'%(L,TRH(d6[1],3,L,2),TRH(d6[1],3,L,2,1/16/pi**2),TRH(d8[1],7,L,4),TRH(d6[1]/45,3,L,2)))
for L in(1e9,2e10,5e10): print('  C for T_RH=Lambda=%.0e: dim6 %.1e dim8 %.1e'%(L,(L/TRH(d6[1],3,L,2))**-1.5,(L/TRH(d8[1],7,L,4))**-3.5))
k=gr[1]/M**4/(h1*req); print('gravitons: Delta N=%.2e (T/1e15)^3 ; as n_S/n_eq at 1e15 GeV %.1e, at 5.8e15 %.1e'%(3*dN*k*1e45/3,k*1e45/3,k*(5.8e15)**3/3))
s2=.01/(16*pi**2)**2; print('C^2 delta/(16pi^2)^2 at C=1: %.1e ; C from 6e-21: %.1e, 3e-20: %.1e, flavour (1.5e-28 / 5.1e-6): %.1e, and with the uncalibrated 4.4e-28: %.1e'%(s2,(6e-21/s2)**.5,(3e-20/s2)**.5,(1.5e-28/5.1e-6/s2)**.5,(4.4e-28/5.1e-6/s2)**.5))
fr=106.75/1.75*dN; print('inflaton branching to S for .05: %.4f'%(.05/(fr+.05)))
# ---------- thermal potential: forward scattering on fermions f and bosons b, own quadrature (principal values by symmetric log)
g2,gp2=.6478**2,.3583**2; v0=174.1; d=.01
def V(p,T):
    r=np.sqrt(max(0,1-(T/160.)**2)); out=0
    for G,m in((g2/2,80.4*r),(g2*(1+gp2/g2)/4,91.2*r)):
        a=max(m,1e-4*T)**2
        def one(k,E,f):  # 4G int k^2dk/(8pi^2E) f int dc X/2*(1/(X+a)+1/(X-a)), X=2p(E-kc)
            lo,hi=2*p*(E-k),2*p*(E+k); I=lambda y:y-a/2*np.log((y+a)/(abs(y-a)+1e-12*a)); return k*k/(8*pi**2*E)*f*(I(hi)-I(np.maximum(lo,2*p*a/(E+k) if E is not k else 0)))/(2*p*k)
        k=np.exp(np.linspace(np.log(1e-4*T),np.log(40*T),6000)); lk=np.log(k); E=np.sqrt(k*k+a)
        out+=4*G*np.trapezoid(k*(one(k,k,1/(np.exp(k/T)+1))+one(k,E,1/(np.exp(E/T)-1))),lk)
    return out/(2*p)
print('checks: low T (T=1,p=3) V/(Notzold-Raffelt) = %.4f ; v=0: 2pV/T^2=%.4f, asymptotic mass (3g^2+g\'^2)/16=%.4f'%(V(3.,1.)/(-7*pi**2/45*3*(g2/2/80.4**4+(g2+gp2)/4/91.2**4)),2*600*V(600,159.99999)/160**2,(3*g2+gp2)/16))
Ts=np.exp(np.linspace(np.log(5),np.log(159.5),130)); xs=np.linspace(.1,10,60); VT=np.array([[V(x*T,T) for x in xs] for T in Ts])
gst=lambda T:np.interp(np.log(T),np.log([5,10,40,80,160]),[80,86,92,99,104.]); H=lambda T:np.sqrt(pi**2*gst(T)/90)*T*T/M; wx=xs**2/(np.exp(xs)+1); wx/=np.trapezoid(wx,xs); lT=np.log(Ts)
for n,m in(('A',3.54e-12),('B',22.64e-12)):
    Pr=np.zeros(len(xs)); Po={c:np.zeros(len(xs)) for c in(.1,.5,2)}
    for j,x in enumerate(xs):
        De=d*x*Ts-VT[:,j]; mt=m*np.sqrt(1-(Ts/160)**2)
        for i in np.where(np.diff(np.sign(De)))[0]:
            sl=abs(De[i+1]-De[i])/(lT[i+1]-lT[i]); Pr[j]+=2*pi*mt[i]**2/(H(Ts[i])*sl)
        low=1.27*(1.16638e-5)**2*x*Ts**5
        for c in Po: G=low*c*.1*Ts/(low+c*.1*Ts); Po[c][j]=np.trapezoid(G*mt**2/(De**2+G**2/4)/H(Ts),lT) if not Pr[j] else 0
    print("%s: crossing only, thermal average n_S/n_eq=%.2e (largest per mode %.1e at p/T=%.1f; crossing for p/T<%.2f); modes without crossing add %s"%(n,np.trapezoid(wx*Pr,xs),Pr.max(),xs[Pr.argmax()],xs[Pr>0].max(),{c:'%.1e'%np.trapezoid(wx*q,xs) for c,q in Po.items()}))
print('V/(delta p) at p/T=1: '+', '.join('%g GeV %.2f'%(T,V(T,T)/(d*T)) for T in(10,20,30,40,60,100,158)))
print('portal above 160 GeV, rate y^2 T/8 per S: '+', '.join('%s %.1e'%(n,(m/v0)**2*160/8/(h1*160**2)) for n,m in(('A',3.54e-12),('B',22.64e-12))))
