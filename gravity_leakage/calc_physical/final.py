"""Step 8. regulator scan, on-shell residue (tree theorem) check, numbers."""
import numpy as np, sympy as sp, pickle
from scipy.integrate import quad
from trace import c1,c2,c13,c14,y
from matter import xi
M=2.4e18; ae=pickle.load(open('aether.pkl','rb'))
f={P:sp.lambdify((y,c14,c2,xi),ae[P],'numpy') for P in ae}
gr={'VF':lambda Y,x:5/3*(3*Y*Y-1)/(1+Y*Y)**2,'SF':lambda Y,x:-(24*x*x+8*x-1)/3*(3*Y*Y-1)/(1+Y*Y)**2}
def ang(g,pts): return 2*sum(quad(g,a,b,epsabs=0,epsrel=1e-10,limit=400)[0] for a,b in zip(pts[:-1],pts[1:]))
def J(P,x,a,b,prof):
    """prof(chi): Lambda_eff^2/Lambda^2 as function of angle; K-integral int 2K dK f / Lambda^2; aether part only"""
    s=np.sqrt(b*(2-a)/a/(2+3*b)); pts=[0,.1/s,1/s,10/s,.3,np.pi/2]; pts=sorted(p for p in pts if p<=np.pi/2)
    return ang(lambda c:f[P](np.cos(c)/np.sin(c) if c>0 else 1e12,a,b,x)*prof(c,s),pts)
O4=lambda c,s:1.; SPM=lambda c,s:1/max(np.sin(c),1e-300)**2; OWN=lambda c,s:1/(np.cos(c)**2+s*s*np.sin(c)**2)
prof={'O(4) sharp':1.,'O(4) exp(-K2/L2)':quad(lambda K:2*K*np.exp(-K*K),0,20)[0],'O(4) [L2/(K2+L2)]^2':quad(lambda u:1/(1+u)**2,0,np.inf)[0],'O(4) [L2/(K2+L2)]^3':quad(lambda u:1/(1+u)**3,0,np.inf)[0]}
bm={'A':(2e-7,2.8e-4),'B':(2e-7,2.4e-3)}
if __name__=='__main__':
    print('O(4) profile factors (multiply Lambda^2):',prof)
    for b,(a,cc) in bm.items():
        s=np.sqrt(cc*(2-a)/a/(2+3*cc)); print('\nbenchmark',b,'s0=',s)
        for P,x in (('VF',0),('SF',0),('SF',-1/6),('SF',1.)):
            j4,js,jo=J(P,x,a,cc,O4),J(P,x,a,cc,SPM),J(P,x,a,cc,OWN)
            # LV regulator w^2+(1+c2)k^2<L^2 on whole exchange
            v=1+cc; lv=ang(lambda q:(gr[P](np.cos(q)/np.sin(q),x))*(1/(np.cos(q)**2+v*np.sin(q)**2)-1),[1e-9,.5,1,np.pi/2])
            print(f'  {P} xi={x:6.3f}: Dc=Dc2/2 in (L/M)^2:  O(4) {j4/16/np.pi**3:10.3e}  |k|<L {js/16/np.pi**3:10.3e}  own cone {jo/16/np.pi**3:10.3e}  regulator cone 1+c2 {lv/16/np.pi**3:10.3e}  paper c2/16pi^2 {cc/16/np.pi**2:9.3e}')
            for L in (1e9,1e10,1e11,1e13):
                z=(L/M)**2/16/np.pi**3
                print(f'     L={L:.0e}: O(4) {j4*z:10.2e}   |k|<L {js*z:10.2e}   c2-regulator {lv*z:10.2e}   paper {cc*z*np.pi:9.2e}')
        # cutoffs for |Dc|=1e-20, and tau criterion 1e-29 using Ytau^2/16pi^2 ln
        Yt=1.777/174.; 
        for nm,P,x,pf in (('O(4)','VF',0,O4),('|k|<L','VF',0,SPM)):
            j=abs(J(P,x,a,cc,pf))/16/np.pi**3; print(f'  Lambda for |Dc(V-F)|=1e-20, {nm}: {M*np.sqrt(1e-20/j):.2e}')
        for nm,pf in (('O(4)',O4),('|k|<L',SPM)):
            j=abs(J('SF',0,a,cc,pf))/16/np.pi**3
            g=lambda L:j*(L/M)**2*Yt**2/16/np.pi**2*np.log(L/125)-1e-29
            from scipy.optimize import brentq
            print(f'  Lambda for tau term 1e-29 (xi=0), {nm}: {brentq(g,1e3,1e18):.2e}  ; c_tautau at 1e11: {g(1e11)+1e-29:.1e}')
        lvj=5*cc/192/np.pi**2/2; print(f'  c2-size regulator LV: Lambda for V-F 1e-20: {M*np.sqrt(1e-20/lvj):.2e}')
        lj=cc/384/np.pi**2; g=lambda L:lj*(L/M)**2*Yt**2/16/np.pi**2*np.log(L/125)-1e-29; print(f'     and tau 1e-29 (xi=0): {brentq(g,1e3,1e18):.2e}')
        print(f'  minimal c14 for k_sc>L=1e11: c1->oo {(1e11/M/np.sqrt(4*np.pi))**(4/3)*cc**(1/3):.1e},  c1=c14 {(1e11/M/np.sqrt(16*np.pi/8.87))**.8*cc**.6:.1e}')
        lg=a/2/(8*np.pi**3)*40*np.pi/3*(125/M)**2*np.log(1e11/125); print(f'  robust log Higgs mass term xi=0, L=1e11: Dc2={-lg:.1e};  p^4 log at p=1 PeV, F,V: Dc2={-a/2/(8*np.pi**3)*16*np.pi/5*(1e6/M)**2*np.log(1e11/1e6):.1e}')
    # limits
    for a,cc in ((2e-7,0),(0,3e-4)): print('limit c14,c2=',a,cc,[float(f['SF'](.7,a if a else 1e-30,cc,0.3))])
    # closed forms against quadrature
    a,cc=.03,.4; s=np.sqrt(cc*(2-a)/a/(2+3*cc)); ys=sp.Symbol('s',positive=True)
    for P in ('VF','SF'):
        J4,Js=pickle.load(open(f'J_{P}.pkl','rb')); z=a/(2-a)
        print(P,'closed/quad O(4)',z*float(J4.subs({ys:s,xi:.2})),J(P,.2,a,cc,O4),' |k|',z*float(Js.subs({ys:s,xi:.2})),J(P,.2,a,cc,SPM))
