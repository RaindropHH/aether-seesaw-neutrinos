"""Exact evolution for the 'aether seesaw' and for ordinary massive neutrinos. numpy only.

Units: eV and eV^-1 unless stated. Basis (nu_e,nu_mu,nu_tau,S_1,S_2,S_3); the common phase p*L is removed.
   H6 = [[ V - chat*p , m'^dag ], [ m' , delta*p ]]      (draft Eq. 5; chat is the draft's radiative term, optional)
Two independent solvers:
  light_block : exact block-diagonalisation. The light invariant subspace is {(v, X v)} with X the solution of
                X = -(m' - X (A + m'^dag X))/(delta p). No expansion in 1/E is made; no cancellation of delta*p occurs.
  full6       : direct eigendecomposition of H6 (used at small delta, where delta*p is not huge, and for checks).
"""
import numpy as np
GF=1.1663787e-23; HBARC=1.973269804e-7           # eV^-2 ; eV m
NA=6.02214076e23; V_HIGGS=174.0e9                 # eV
VCC_UNIT=np.sqrt(2)*GF*NA*(HBARC*100)**3          # eV per (mol e/cm^3); V_CC = VCC_UNIT*rho*Ye
KM=1e3/HBARC                                      # eV^-1

# JUNO 2609.37895 (abstract); theta23, deltaCP representative (T2K/NOvA/DeepCore-compatible); theta13 Daya Bay-like pull of JUNO release
BEST=dict(s12=0.3036,s13=0.0217,s23=0.51,dcp=1.2*np.pi,d21=7.388e-5,d31=2.509e-3)

def pmns(s12,s13,s23,dcp):
    a,b,c=np.sqrt([s12,s13,s23]); ca,cb,cc=np.sqrt([1-s12,1-s13,1-s23]); e=np.exp(1j*dcp)
    return np.array([[ca*cb,a*cb,b/e],[-a*cc-ca*c*b*e,ca*cc-a*c*b*e,c*cb],[a*c-ca*cc*b*e,-ca*c-a*cc*b*e,cc*cb]])

class Model:
    """kind '3nu' (ordinary mass), 'as' (aether seesaw). d31<0 = inverted. mu02 = common offset (eV^2)."""
    def __init__(s,kind='3nu',delta=None,mu02=0.,lnL=None,n=-1.,E0=None,**osc):
        o=dict(BEST); o.update(osc); s.o=o; s.kind=kind; s.delta=delta; s.mu02=mu02; s.lnL=lnL; s.n=n; s.E0=E0
        s.U=pmns(o['s12'],o['s13'],o['s23'],o['dcp']); s.M2=np.array([0,o['d21'],o['d31']])
        if kind=='as':
            s.mp2=delta/2*(mu02+s.M2.max()-s.M2)              # portal eigenvalues m'_i^2 (draft Eq. 19), >=0
            s.Mneg=-2*s.mp2/delta
            s.c=0. if lnL is None else delta*np.abs(s.Mneg)*lnL/(16*np.pi**2*V_HIGGS**2)
    def H3(s,E,V=0.,anti=False):
        """3x3 effective Hamiltonian, shape E.shape+(3,3). For 'as': exact light block, orthonormalised."""
        E=np.atleast_1d(np.asarray(E,float)); U=s.U.conj() if anti else s.U
        Vm=np.zeros(E.shape+(3,3),complex); Vm[...,0,0]=(-1 if anti else 1)*V
        if s.kind=='3nu':
            f=1/(2*E) if s.n==-1 else (E/s.E0)**s.n/(2*s.E0)
            return (U*s.M2)@U.conj().T*f[...,None,None]+Vm
        X=s.X(E,V,anti); W=X.conj().swapaxes(-1,-2)@X; md=s.mprime(anti).conj().T
        A=Vm-(U*s.c)@U.conj().T*E[...,None,None] if s.lnL is not None else Vm
        h=A+md@X; w,Q=np.linalg.eigh(W); r=np.sqrt(1+np.maximum(w,0))
        G=(Q*r[...,None,:])@Q.conj().swapaxes(-1,-2); Gi=(Q/r[...,None,:])@Q.conj().swapaxes(-1,-2)
        h=G@h@Gi; return (h+h.conj().swapaxes(-1,-2))/2
    def mprime(s,anti=False):
        U=s.U.conj() if anti else s.U; return (np.sqrt(s.mp2)[:,None]*U.conj().T)*(-1 if anti else 1)
    def X(s,E,V=0.,anti=False,VNC=0.):
        E=np.atleast_1d(np.asarray(E,float)); m=s.mprime(anti); md=m.conj().T; dp=(s.delta*E)[...,None,None]
        A=np.zeros(E.shape+(3,3),complex); sg=-1 if anti else 1; A[...,0,0]=sg*V; A=A+sg*VNC*np.eye(3)
        U=s.U.conj() if anti else s.U
        if s.lnL is not None: A=A-(U*s.c)@U.conj().T*E[...,None,None]
        X=-m/dp+0j
        for _ in range(200):
            Xn=-(m-X@(A+md@X))/dp; e=np.abs(Xn-X).max()/(np.abs(Xn).max()+1e-300); X=Xn
            if e<2e-15: return X
        if e>1e-10: raise RuntimeError('light_block did not converge (delta*p too small): use full6')
        return X
    def H6(s,E,V=0.,VNC=0.,anti=False):
        E=np.atleast_1d(np.asarray(E,float)); sg=-1 if anti else 1; m=s.mprime(anti)
        H=np.zeros(E.shape+(6,6),complex); H[...,3:,:3]=m; H[...,:3,3:]=m.conj().T
        i=np.arange(3); H[...,i,i]=sg*VNC; H[...,0,0]+=sg*V; H[...,i+3,i+3]=(s.delta*E)[...,None]
        if s.lnL is not None:
            U=s.U.conj() if anti else s.U; H[...,:3,:3]-=(U*s.c)@U.conj().T*E[...,None,None]
        return H
    def prob(s,E,L,V=0.,anti=False,VNC=0.,solver='auto',avg_heavy=True):
        """P[...,b,a] = P(nu_a->nu_b). E eV, L eV^-1 (broadcast over E)."""
        E=np.atleast_1d(np.asarray(E,float)); L=np.broadcast_to(np.asarray(L,float),E.shape)
        if s.kind=='3nu':
            w,Q=np.linalg.eigh(s.H3(E,V,anti)); A=(Q*np.exp(-1j*w*L[...,None])[...,None,:])@Q.conj().swapaxes(-1,-2)
            return np.abs(A)**2
        if solver=='auto': solver='light' if s.delta*E.min()>1e4*max(np.sqrt(s.mp2.max()),1e-300) else 'full6'
        if solver=='full6':
            w,Q=np.linalg.eigh(s.H6(E,V,VNC,anti)); A=(Q*np.exp(-1j*w*L[...,None])[...,None,:])@Q.conj().swapaxes(-1,-2)
            return np.abs(A[...,:3,:3])**2
        X=s.X(E,V,anti); W=X.conj().swapaxes(-1,-2)@X; w0,Q0=np.linalg.eigh(W); r=1/np.sqrt(1+np.maximum(w0,0))
        Gi=(Q0*r[...,None,:])@Q0.conj().swapaxes(-1,-2)
        w,Q=np.linalg.eigh(s.H3(E,V,anti)); A=(Q*np.exp(-1j*w*L[...,None])[...,None,:])@Q.conj().swapaxes(-1,-2)
        P=np.abs(Gi@A@Gi)**2                      # light branch; heavy branch adds |X|^4 (its phase delta*p*L is unobservable)
        return P

def evolve_layers(model,E,layers,anti=False):
    """E (N,), layers: list of (L[N] eV^-1, V[N] eV). Returns amplitude (N,3,3) = product of layer propagators."""
    S=np.broadcast_to(np.eye(3,dtype=complex),(len(E),3,3)).copy(); Eu,inv=np.unique(E,return_inverse=True); H0=model.H3(Eu,0.,anti)[inv]; memo={}
    lay=np.diag([1.,0,0])*(-1 if anti else 1)                  # V commutes with the reduction up to V/(delta p) < 1e-10
    for L,V in layers:
        key=(float(V.max()),float(np.sum(L)))
        if key not in memo:
            w,Q=np.linalg.eigh(H0+np.asarray(V)[:,None,None]*lay); memo[key]=(Q*np.exp(-1j*w*np.asarray(L)[:,None])[:,None,:])@Q.conj().swapaxes(-1,-2)
        S=memo[key]@S
    return S

# Earth: PREM (Dziewonski & Anderson 1981), densities averaged in shells; coefficients from memory, checked by total mass in tests.py
def prem(r):
    x=r/6371.; 
    return np.select([r<1221.5,r<3480,r<5701,r<5771,r<5971,r<6151,r<6346.6,r<6356,r<=6371.0001],
     [13.0885-8.8381*x**2,12.5815-1.2638*x-3.6426*x**2-5.5281*x**3,7.9565-6.4761*x+5.5283*x**2-3.0807*x**3,5.3197-1.4836*x,11.2494-8.0298*x,7.1089-3.8045*x,2.691+0.6924*x,2.9,2.6],0.)
_edges=np.array([0,400,800,1221.5,1700,2200,2700,3100,3480,3900,4400,4900,5300,5701,5971,6151,6346.6,6371.])
_mid=[np.linspace(a,b,50) for a,b in zip(_edges[:-1],_edges[1:])]
_rho=np.array([np.average(prem(np.clip(m,a+1e-6,b-1e-6)),weights=m**2) for m,a,b in zip(_mid,_edges[:-1],_edges[1:])])
_ye=np.where(_edges[1:]<=3480,0.466,0.496)
def earth_layers(cz,h=20.):
    """symmetric list of (L km, V eV) for zenith angles cz (array); detector at the surface, production height h km."""
    cz=np.asarray(cz,float); R=6371.; b=R*np.sqrt(1-cz**2)
    atm=-R*np.maximum(cz,-1)+np.sqrt((R*cz)**2+2*R*h+h*h)       # total path from production to detector
    inside=np.where(cz<0,-2*R*cz,0.); chord=[]
    half=[np.where(cz<0,np.sqrt(np.maximum(e**2-b**2,0)),0) for e in _edges]
    seg=[half[i+1]-half[i] for i in range(len(_rho))]            # half-lengths, inner to outer
    lay=[(atm-inside,np.zeros_like(cz))]
    for i in list(range(len(_rho)))[::-1]: lay.append((seg[i],np.full_like(cz,VCC_UNIT*_rho[i]*_ye[i])))
    for i in range(len(_rho)): lay.append((seg[i],np.full_like(cz,VCC_UNIT*_rho[i]*_ye[i])))
    return [(L*KM,V) for L,V in lay]

def lm(res,x0,step,it=60,lam=1e-3,tol=1e-6,verbose=False):
    """Levenberg-Marquardt with a numerical Jacobian. res(x)-> residual vector. Returns x, chi2, cov."""
    x=np.array(x0,float); r=res(x); c=r@r; step=np.asarray(step,float)
    for k in range(it):
        J=np.array([(res(x+h)-res(x-h))/2 for h in np.diag(step)]).T      # in units of step
        A=J.T@J; g=J.T@r; ok=False
        for _ in range(12):
            dx=-np.linalg.solve(A+lam*np.diag(np.diag(A)+1e-12),g); rn=res(x+dx*step); cn=rn@rn
            if np.isfinite(cn) and cn<=c: ok=True; break
            lam*=5
        if not ok: break
        dc=c-cn; x=x+dx*step; r=rn; c=cn; lam=max(lam/10,1e-9)
        if verbose: print(k,c)
        if dc<tol: break
    J=np.array([(res(x+h)-res(x-h))/2 for h in np.diag(step)]).T
    return x,c,np.linalg.pinv(J.T@J)*np.outer(step,step)
