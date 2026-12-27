"""Own check of the aligned loop term, the dilution of c_tautau and the speed running. GeV unless stated."""
import numpy as np
from scipy.integrate import quad,solve_ivp
v=174.; d31=2.509e-21; d21=7.388e-23; mH=125.
def ell(E,d,L=1e10):   # derived by hand: Feynman parameter x on the S cone (speed s), a=xs^2+1-x, D=(1-x)[m^2+x(1-x)E^2(s^2-1)/a]
    s=1+d; a=lambda x:x*s*s+1-x
    return quad(lambda x:.5*(1-x)*(a(x)**-1.5+s*a(x)**-2.5)*np.log(L*L/((1-x)*(mH**2+x*(1-x)*E*E*(s*s-1)/a(x)))),0,1,limit=500,points=[1e-6,1e-4,1e-2,.99])[0]
s_=lambda E,d,l=None:2*E*E*d*(ell(E,d) if l is None else l)/(16*np.pi**2*v*v)
l0=np.log(1e10/mH)
print('ell(E), delta=.01: '+', '.join('%.0e %.2f'%(E,ell(E,.01)) for E in(1e3,6e4,1e5,1e6,2e6))+' ; plain log %.2f'%l0)
print('aligned/mass at 100 TeV: plain %.0f, with S speed %.0f ; sqrt(2 delta)E=%.1f TeV, mu_eff=%.1f TeV'%(s_(1e5,.01,l0),s_(1e5,.01),np.sqrt(.02)*100,1e10*np.exp(-ell(1e5,.01))/1e3))
print('atmospheric limit: delta with delta*ell(E)=.059*18.2: '+', '.join('%.0e: %.3f'%(E,min(np.linspace(.055,.08,2501),key=lambda d:abs(d*ell(E,d)-.059*l0))) for E in(4e2,1e3,3e3,1.8e4)))
print('E_LV(.01)=%.2f TeV -> %.2f'%(v*np.sqrt(8*np.pi**2/.01/l0)/1e3, [E for E in np.linspace(3e3,4.5e3,1501) if s_(E,.01)>=1][0]/1e3))
# ---- flavour composition. 2E H = M^2(1+s) - 2cE^2 P = (1+s)[M^2 - 2 (c/(1+s)) E^2 P]: at one energy the critical c is EXACTLY (1+s) times the critical c without aligned term
def U(s12=.3036,s23=.51,s13=.0217,dl=1.2*np.pi):
    a,b,c=np.sqrt([s12,s23,s13]); A,B,C=np.sqrt([1-s12,1-s23,1-s13]); e=np.exp(1j*dl)
    return np.array([[A*C,a*C,c/e],[-a*B-A*b*c*e,A*B-a*b*c*e,b*C],[a*b-A*B*c*e,-A*b-a*B*c*e,B*C]])
M2=(U()*np.array([0,d21,d31]))@U().conj().T
def f(c,E,s=0,src=(1/3,2/3,0)):
    h=(M2*(1+s)).astype(complex); h[2,2]-=2*c*E*E; w,q=np.linalg.eigh(h/abs(h).max()); q=abs(q)**2; return q@(q.T@np.array(src))
sh=lambda c,E,s=0:abs(f(c,E,s)-f(0,E)).max()
print('shift at 2e-31, 100 TeV, delta=0: c>0 %.3f, c<0 %.3f'%(sh(2e-31,1e5),sh(-2e-31,1e5)))
def ccrit(s,sg,E=1e5,t=None):
    t=sh(2e-31,1e5) if t is None else t; g=np.geomspace(1e-32,1e-25,20001); return next(c for c in g if sh(sg*c,E,s)>=t)
for lab,s in(('plain log (paper)',s_(1e5,.01,l0)),('corrected log',s_(1e5,.01))): print("paper's own definition (shift .25 at 100 TeV): %-18s c_crit=%.2e (+), %.2e (-)"%(lab,ccrit(s,1),ccrit(s,-1)))
print('dilution 1+s(E) at delta=.01: '+', '.join('%d TeV %.0f'%(E/1e3,1+s_(E,.01)) for E in(6e4,8e4,1e5,1.1e5,1.12e5,1.26e5,1.6e5,2e5)))
Ee=next(E for E in np.linspace(9e4,1.3e5,4001) if 1+s_(E,.01)>=749); print('  749 (middle of 736-762) corresponds to E=%.0f TeV'%(Ee/1e3))
print('  other delta at that energy, 2e-31(1+s): '+', '.join('%g: %.1e'%(d,2e-31*(1+s_(Ee,d))) for d in(2e-6,1e-5,1e-4,1e-3,.01,.05))+' ; r=.3,.1,.03: '+', '.join('%.1e'%(2e-31*(1+r*s_(Ee,.01))) for r in(.3,.1,.03)))
print('published limits as kappa*(d31/2)*E^(2-d): (2e-26,2e-31,2e-37,3e-42,3e-47,2e-52)'); L=[2e-26,2e-31,2e-37,3e-42,3e-47,2e-52]; mine=[2.78,2.53,30.8,21.4,31.4,49.5]
print('  E from neighbouring dimensions c_d/c_(d+1): published '+', '.join('%.0f'%(L[i]/L[i+1]/1e3) for i in range(5))+' TeV ; HESE recast '+', '.join('%.0f'%(L[i]*mine[i]/L[i+1]/mine[i+1]/1e3) for i in range(5))+' TeV')
print('  rounding of 2e-26 and 2e-31 to one digit: E between %.0f and %.0f TeV -> c_crit(.01) between %.1e and %.1e'%(60,167,1.5e-31*(1+s_(6e4,.01)),2.5e-31*(1+s_(1.67e5,.01))))
# ---- speed running, equations typed from 1003.2364 (eqs. for c_H,c_3,..) plus Yukawa terms from 1102.0789 linearised
K=16*np.pi**2; lab=['H','1','2','3']+[a+str(i) for i in(1,2,3) for a in'LEQUD']; I={n:i for i,n in enumerate(lab)}
def rge(L,y0,mu0):
    b=np.array([41/10,-19/6,-7]); 
    def F(t,Y):
        g1,g2,g3,yt,yb,yl=Y[:6]; c=Y[6:]; G=[g1*g1,g2*g2,g3*g3]; S=3*yt**2+3*yb**2+yl**2; dc=np.zeros(19); q=lambda n:c[I[n]]; m=lambda a:sum(q(a+str(i)) for i in(1,2,3))/3
        dc[I['H']]=.6*G[0]*(q('H')-q('1'))+3*G[1]*(q('H')-q('2'))+2*yl**2*(q('H')-(q('L3')+q('E3'))/2)+6*yt**2*(q('H')-(q('Q3')+q('U3'))/2)+6*yb**2*(q('H')-(q('Q3')+q('D3'))/2)
        dc[I['3']]=G[2]*(8*q('3')-4*m('Q')-2*m('U')-2*m('D')); dc[I['2']]=G[1]*(25*q('2')-6*m('L')-18*m('Q')-q('H'))/3
        dc[I['1']]=G[0]*(41*q('1')-q('H')-4*m('D')-12*m('E')-6*m('L')-2*m('Q')-16*m('U'))/5
        for i in'123':
            t3=i=='3'; dc[I['E'+i]]=16/5*G[0]*(q('E'+i)-q('1'))+(2*yl**2*(q('E3')-q('L3')/3-2*q('H')/3) if t3 else 0)
            dc[I['L'+i]]=.8*G[0]*(q('L'+i)-q('1'))+4*G[1]*(q('L'+i)-q('2'))+(yl**2*(q('L3')-q('E3')/3-2*q('H')/3) if t3 else 0)
            dc[I['Q'+i]]=64/9*G[2]*(q('Q'+i)-q('3'))+4/45*G[0]*(q('Q'+i)-q('1'))+4*G[1]*(q('Q'+i)-q('2'))+((yt**2*(q('Q3')-q('U3')/3-2*q('H')/3)+yb**2*(q('Q3')-q('D3')/3-2*q('H')/3)) if t3 else 0)
            dc[I['U'+i]]=64/9*G[2]*(q('U'+i)-q('3'))+64/45*G[0]*(q('U'+i)-q('1'))+(2*yt**2*(q('U3')-q('Q3')/3-2*q('H')/3) if t3 else 0)
            dc[I['D'+i]]=64/9*G[2]*(q('D'+i)-q('3'))+16/45*G[0]*(q('D'+i)-q('1'))+(2*yb**2*(q('D3')-q('Q3')/3-2*q('H')/3) if t3 else 0)
        dy=[b[0]*g1**3,b[1]*g2**3,b[2]*g3**3,yt*(1.5*yt**2-1.5*yb**2+S-.85*G[0]-2.25*G[1]-8*G[2]),yb*(1.5*yb**2-1.5*yt**2+S-.25*G[0]-2.25*G[1]-8*G[2]),yl*(1.5*yl**2+S-2.25*G[0]-2.25*G[1])]
        return np.r_[dy,dc]/K
    T=np.log(L/mu0); up=solve_ivp(lambda t,Y:F(t,np.r_[Y,np.zeros(19)])[:6],(0,T),y0,rtol=1e-10,atol=1e-14,dense_output=True); o=[]
    for kind in('H','V'):
        c=np.zeros(19); 
        if kind=='H': c[0]=1
        else: c[1:4]=1
        z=solve_ivp(F,(T,0),np.r_[up.y[:,-1],c],rtol=1e-11,atol=1e-20).y[6:,-1]; o.append(z[I['L3']]-z[I['L2']])
    t=np.linspace(0,T,4001); return o,np.trapezoid(up.sol(t)[5]**2,t)/K
S_={'old':([.4626,.6478,1.1666,.937,.0155,.0100],173.),'HuangZhou':([np.sqrt(5/3)*.358545,.64765,1.1618,np.sqrt(2)*161.98/246,np.sqrt(2)*2.702/246,np.sqrt(2)*1.73850/246],173.1)}
print('running: c_L3-c_L2 for a deficit 1 of the Higgs | of all gauge bosons ; ratio to Int Y_tau^2/16pi^2')
R={}
for n,(y,m0) in S_.items():
    for L in(1e10,1e11): (h,g),J=rge(L,y,m0); R[n,L]=(h,g); print('  %-10s %.0e  %.4e | %.4e ; %.4f'%(n,L,h,g,h/J))
from scipy.optimize import brentq
for n in S_:
    for M in(2.4e18,2.4353e18):
        o=[]
        for c2 in(2.8e-4,2.47e-3):
            def ct(L): # c_tautau = v_numu-v_nutau = c_L3-c_L2 ; c_H=-(v_H-v_F), c_V=-(v_V-v_F)
                w=np.log10(L)-10; h=R[n,1e10][0]*(R[n,1e11][0]/R[n,1e10][0])**w; g=R[n,1e10][1]*(R[n,1e11][1]/R[n,1e10][1])**w; X=L*L/16/np.pi**2/M**2; kS=c2/24-2e-7/12; kV=5*c2/24+5e-8; return X*(-h*kS-g*kV)
            o.append('c(1e10)=%.2e, L(1.54e-28)=%.2e L(1.23e-28)=%.2e L(3e-29)=%.1e L(8.3e-30)=%.1e'%(ct(1e10),*[brentq(lambda l:abs(ct(np.exp(l)))-c,np.log(1e8),np.log(1e13)) and np.exp(brentq(lambda l:abs(ct(np.exp(l)))-c,np.log(1e8),np.log(1e13))) for c in(1.54e-28,1.23e-28,3e-29,8.3e-30)]))
        print('  %-10s M=%.4e  A: %s\n %37s B: %s'%(n,M,o[0],'',o[1]))
