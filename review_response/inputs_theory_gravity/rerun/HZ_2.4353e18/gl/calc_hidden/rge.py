"""One-loop running of dimension-4 speed deficits c_X (E=(1-c_X)p) in the full SM from Lambda to 173 GeV,
then QED+QCD to 1.8 GeV / leptons.  Linear in c: solved as a transfer matrix.
Gauge part = Giudice-Raidal-Strumia 1003.2364 eq.(42),(44); Yukawa part = yukawa_check.py (own derivation).
Inputs at 173 GeV (from memory, SM MSbar): g1=.4626 g2=.6478 g3=1.1666 yt=.937 yb=.0155 ytau=.0100.
CKM neglected (lepton result does not need it)."""
import numpy as np
from scipy.integrate import solve_ivp
G=['1','2','3']; names=['H','B','W','G']+[f+str(i) for i in(1,2,3) for f in('L','E','Q','U','D')]
ix={n:i for i,n in enumerate(names)}; N=len(names)
C={'L':(.6*.25,.75,0),'E':(.6,0,0),'Q':(.6/36,.75,4/3),'U':(.6*4/9,0,4/3),'D':(.6/9,0,4/3),'H':(.6*.25,.75,0)}
# sum over components of T^2 per gauge group (b contributions 2/3 Weyl, 1/3 complex scalar)
T={'L':(.6*.25*2,.5,0),'E':(.6,0,0),'Q':(.6/36*6,1.5,1),'U':(.6*4/9*3,0,.5),'D':(.6/9*3,0,.5),'H':(.6*.25*2,.5,0)}
MZ=173.1; r_mu,r_e=.10566/1.77686,.000511/1.77686
def couplings(L):
    k=16*np.pi**2; b=np.array([41/10,-19/6,-7])
    def f(t,y):
        g=y[:3]; yt,yb,yl=y[3:]; S=3*yt**2+3*yb**2+yl**2
        return np.r_[b*g**3, yt*(1.5*yt**2-1.5*yb**2+S-17/20*g[0]**2-9/4*g[1]**2-8*g[2]**2),
          yb*(1.5*yb**2-1.5*yt**2+S-.25*g[0]**2-9/4*g[1]**2-8*g[2]**2), yl*(1.5*yl**2+S-9/4*g[0]**2-9/4*g[1]**2)]/k
    return solve_ivp(f,(0,np.log(L/MZ)),[0.4628796046219794, 0.64765, 1.1618, 0.9311963936308697, 0.015533353843626434, 0.009994350724331812],dense_output=True,rtol=1e-10,atol=1e-13).sol
def gamma(y,yuk=True):
    """dc/dlnmu = Gamma c"""
    g2=y[:3]**2; yt,yb,yl=y[3:]*(1 if yuk else 0); M=np.zeros((N,N)); A=['B','W','G']
    def add(i,co,targets):  # co*(c_i - sum w c_j), weights sum to 1
        M[ix[i],ix[i]]+=co
        for j,w in targets: M[ix[i],ix[j]]-=co*w
    for n in names:
        s=n[0]
        if n in A: continue
        for a in range(3):
            co=(4 if s=='H' else 16/3)*g2[a]*C[s][a]
            if co: add(n,co,[(A[a],1)])
            co=2*g2[a]*(1/3 if s=='H' else 2/3)*T[s][a]
            if co: add(A[a],co,[(n,1)])
    lep={1:yl*r_e,2:yl*r_mu,3:yl}
    for i in (1,2,3):
        add('L%d'%i,lep[i]**2,[('E%d'%i,1/3),('H',2/3)]); add('E%d'%i,2*lep[i]**2,[('L%d'%i,1/3),('H',2/3)])
        add('H',2*lep[i]**2,[('L%d'%i,.5),('E%d'%i,.5)])
    add('Q3',yt**2,[('U3',1/3),('H',2/3)]);add('U3',2*yt**2,[('Q3',1/3),('H',2/3)]);add('H',6*yt**2,[('Q3',.5),('U3',.5)])
    add('Q3',yb**2,[('D3',1/3),('H',2/3)]);add('D3',2*yb**2,[('Q3',1/3),('H',2/3)]);add('H',6*yb**2,[('Q3',.5),('D3',.5)])
    return M/(16*np.pi**2)
def transfer(L,yuk=True):
    sol=couplings(L); t0=np.log(L/MZ)
    s=solve_ivp(lambda t,c:(gamma(sol(t),yuk)@c.reshape(N,N)).ravel(),(t0,0),np.eye(N).ravel(),rtol=1e-11,atol=1e-22,method='DOP853')
    return s.y[:,-1].reshape(N,N)
def low(U):
    """QED (+QCD) from 173 GeV to 2 GeV, 5 quarks (b,c,tau thresholds ignored: affects c_gamma mildly); returns dict of rows"""
    g1,g2=0.4628796046219794*np.sqrt(.6),0.64765; sw2=g1**2/(g1**2+g2**2); e2=g2**2*sw2
    rows={n:U[ix[n]] for n in names}; gam=(1-sw2)*rows['B']+sw2*rows['W']
    f=['L','E','Q','U','D']; sp=['A','G']; val=[gam,rows['G']]; Q2=[0,0]; col=[0,1]; mult=[0,0]
    for i in(1,2,3):
        for nm,src,q,c,m in [('eL',f'L{i}',1,0,1),('eR',f'E{i}',1,0,1),('uL',f'Q{i}',4/9,1,3),('uR',f'U{i}',4/9,1,3),('dL',f'Q{i}',1/9,1,3),('dR',f'D{i}',1/9,1,3)]:
            if i==3 and nm[0]=='u': continue
            sp.append(nm+str(i)); val.append(rows[src]); Q2.append(q); col.append(c); mult.append(m)
    n=len(sp); V=np.array(val); g3=1.1618; b3=-(11-10/3); 
    def rhs(t,v):
        v=v.reshape(V.shape); gs=g3**2/(1-2*b3*g3**2*t/(16*np.pi**2)); d=np.zeros_like(v)
        for j in range(2,n):
            d[j]+=16/3*e2*Q2[j]*(v[j]-v[0]); d[0]+=2*e2*2/3*Q2[j]*mult[j]*(v[0]-v[j])
            if col[j]: d[j]+=16/3*4/3*gs*(v[j]-v[1]); d[1]+=2*gs*2/3*.5*(v[1]-v[j])
        return (d/(16*np.pi**2)).ravel()
    s=solve_ivp(rhs,(0,np.log(2/173.1)),V.ravel(),rtol=1e-11,atol=1e-22).y[:,-1].reshape(V.shape)
    r={a:s[i] for i,a in enumerate(sp)}
    return dict(numt_nm=rows['L3']-rows['L2'], num_ne=rows['L2']-rows['L1'], e_gam=(r['eL1']+r['eR1'])/2-r['A'], mu_gam=(r['eL2']+r['eR2'])/2-r['A'],
        mu_e=(r['eL2']+r['eR2']-r['eL1']-r['eR1'])/2, nue_e=rows['L1']-(r['eL1']+r['eR1'])/2, eL_eR=r['eL1']-r['eR1'], u_gam=(r['uL1']+r['uR1'])/2-r['A'])
S=np.array([n=='H' for n in names],float); V=np.array([n in('B','W','G') for n in names],float); F=1-S-V
if __name__=='__main__':
    y=couplings(1e11)(5.); print('LI limit: max|Gamma.1| =',abs(gamma(y)@np.ones(N)).max())
    print('Transfer: c(low)= X*[ kS*a + kF*b + kV*c ], a+b+c=0 for every difference')
    for L in (1e9,1e10,1e11,1e13):
        U=transfer(L); o=low(U); lt=couplings(L)
        t=np.linspace(0,np.log(L/MZ),2001); YL=np.trapezoid(lt(t)[5]**2,t)/(16*np.pi**2)
        print('\nLambda=%.0e  Int Y_tau^2 dlnmu/16pi^2 = %.3e ; Y_tau(173)^2 ln(L/125)/16pi^2 = %.3e'%(L,YL,1e-4*np.log(L/125)/(16*np.pi**2)))
        for k,v in o.items(): print('  %-8s S:%+.4e F:%+.4e V:%+.4e  sum %+.1e'%(k,v@S,v@F,v@V,v@np.ones(N)))
        print('   leading log (2/3)(F-S) for numt_nm: %+.4e'%(YL*2/3))
