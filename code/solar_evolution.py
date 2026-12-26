"""Checks the adiabatic solar formula used in the fits: step-by-step evolution through the BS2005 Sun with the exact light-block Hamiltonian,
in the full (not adiabatic) treatment, for massive neutrinos and for the aether seesaw. Result averaged over production radius, energy (phases) and distance."""
import numpy as np
from core import *
from data_fits import Solar
S=Solar(); RS=6.957e8/HBARC
def walk(m,E,r0,n=40000):
    r=np.linspace(r0,1.0,n+1); rm=(r[1:]+r[:-1])/2; h=(1-r0)/n*RS; ne=np.where(rm<S.r[-1],np.exp(np.interp(rm,S.r,np.log(S.ne))),0)
    ne=np.where(rm>=S.r[-1],S.ne[-1]*np.exp(-10.54*(rm-S.r[-1])),ne)      # standard exponential fall-off outside the tabulated zone
    A=np.zeros((len(E),3),complex); A[:,0]=1; H0=m.H3(E*1e6,0.); lay=np.diag([1.,0,0])
    X=None
    for v in VCC_UNIT*ne:
        w,Q=np.linalg.eigh(H0+v*lay); A=np.einsum('eij,ej,ekj,ek->ei',Q,np.exp(-1j*w*h),Q.conj(),A)
    w,Q=np.linalg.eigh(H0); return (np.abs(np.einsum('eij,ei->ej',Q.conj(),A))**2*np.abs(Q[:,0,:])**2).sum(1)      # vacuum mass-basis decoherence on the way to Earth
if __name__=='__main__':
    E=np.array([.3,.862,1.44,3,5,8,12]); print('E [MeV]        ',E)
    for nm,m in (('3nu',Model('3nu')),('aether d=5e-6',Model('as',delta=5e-6))):
        for r0 in (.02,.05,.10):
            ev=np.mean([walk(m,E*(1+x),r0) for x in (-.01,-.005,0,.005,.01)],0) if nm=='3nu' else walk(m,E,r0)
            V=VCC_UNIT*np.exp(np.interp(r0,S.r,np.log(S.ne))); w,Q=np.linalg.eigh(m.H3(E*1e6,V)); w0,Q0=np.linalg.eigh(m.H3(E*1e6,0.)); ad=(np.abs(Q[:,0,:])**2*np.abs(Q0[:,0,:])**2).sum(1)
            print(f'{nm:14s} r0={r0:.2f} evolved-adiabatic:',np.array2string(ev-ad,precision=1))
