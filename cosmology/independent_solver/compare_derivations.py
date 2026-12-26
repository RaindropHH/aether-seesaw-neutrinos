"""Term-by-term: Derivation 1 (derive_covariant/equations.md) vs Derivation 2 (derive_action/EQUATIONS.md), evaluated on random states. M^2=1 units."""
import numpy as np; rng=np.random.default_rng(3); rel=lambda a,b:abs(a-b)/(abs(a)+abs(b)+1e-300); worst={}
def T(n,a,b): worst[n]=max(worst.get(n,0),rel(a,b))
for _ in range(300):
    d=.01; m,p,k,a,H,dHab,eta,dr,Q,S1,W,phi,psi,phd,thu,hp,S,A=rng.uniform(.1,2,18); k*=rng.choice([.01,1,30]); c2=rng.uniform(1e-3,.05); c=g=1+1.5*c2; h2=H*H; HmH=dHab  # H^2-H'=a^2|Hdot|
    # one-particle
    R=np.sqrt((d*p/2)**2+m*m); s=m*m/(R+d*p/2); e=p-s; v=1+d*s/(2*R); w=s*s*(1+d/2)/(R*p); G=s-e*d*s/(2*R); T('G/p = w',G/p,w)
    # EOS factors: 2M^2 c a^2|Hdot| = a^2(rho+P) both
    # sync c14->0 algebraic solve.  Flux-Mom = -k S1.
    K=a*a; s0=-K*k*S1; W_=W*c2*.1; Dk=c2*(k*k+3*HmH)-K*W_; r0=2*k*k*eta+K*dr; det=g*H*Dk-1.5*c2*c2*k*k*H; th2=(g*H*s0-c2*k*k/2*r0)/det; hp2=(Dk*r0-3*c2*H*s0)/det
    E=k*k*eta+K/2*dr; B=-K*k*S1/c2; D=k*k+3*HmH-K*W_/c2; det1=H*(c*D-1.5*c2*k*k); X=(E*D-1.5*c2*H*B)/det1; th1=(c*H*B-k*k*E)/det1; T('sync h',2*X,hp2); T('sync theta_u',th1,th2)
    T('sync eta',K*Q/(2*k*k)+c2/2*(th1+X),K*Q/(2*k*k)+c2/2*(hp2/2+th2))
    # D1's solution must satisfy D2's 00 and khronon equations
    T('00 sync',k*k*eta-g/2*H*2*X-1.5*c2*H*th1,-K/2*dr); T('khronon sync',c2*(k*k+3*HmH)*th1+c2*k*k*X,s0+K*W_*th1)
    # hierarchy sources (D=dlnf0/dlnq =: L), sync, Newtonian
    L=-p; ed=.3; T('Psi0 src S',L*(hp/6+G/p*thu/3),L*(hp/6+w*thu/3)); T('Psi2 src S',L*(hp/15+.4*ed+2/15*G/p*thu),L*(hp/15+2*ed/5+2*w*thu/15)); T('Psi0 src N',-L*(phd-G/p*thu/3),L*(-phd+w*thu/3))
    # Newtonian 00, 0i, khronon incl c14
    c14=.01; Y=phd+H*psi; Z=thu-3*phd-3*H*psi; T('0i N',k*k*Y-c2/2*k*k*Z,.5*k*k*(2*g*Y-c2*thu)); T('00 N',2*(k*k*phi+3*H*Y-1.5*c2*H*Z+c14/2*A),2*k*k*phi+6*g*H*Y-3*c2*H*thu+c14*A)
    T('khronon N',-c2*(k*k*Z+3*HmH*thu)+K*(W*thu-k*S1),-(c2*(k*k+3*HmH)*thu-3*c2*k*k*Y)+K*(-k*S1+W*thu))
    # IC, both orders
    x,y,Rn,Rb=rng.uniform(.01,.9,4); D1,D2=15+4*Rn*c,15+2*Rn*c
    T('IC eta',-x*x*(15-10*c+4*Rn*c)/(12*c*D1)+x*x*y*(16*Rn**2*c*c+100*Rn*c*c+180*Rn*c-125*c+450)/(120*c*D1*D2),x*x*(-(15-10*g+4*g*Rn)/(12*g*(15+4*g*Rn))+y*(16*g*g*Rn**2+100*g*g*Rn+180*g*Rn-125*g+450)/(120*g*(15+2*g*Rn)*(15+4*g*Rn))))
    T('IC theta_nu',-x**3*(15+8*c+4*Rn*c)/(36*c*D1)+x**3*y*(8*Rn**2*c*c-40*Rn*c*c+90*Rn*c+50*c+225)/(240*c*D1*D2),x**3*(-(4*g*Rn+8*g+15)/(36*g*(15+4*g*Rn))+y*(8*g*g*Rn**2-40*g*g*Rn+90*g*Rn+50*g+225)/(240*g*(15+2*g*Rn)*(15+4*g*Rn))))
for n,v in worst.items(): print(f'{n:16s} max rel diff {v:.1e}',' ' if v<1e-9 else '<-- DIFFERENT')
