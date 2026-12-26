"""High-precision redo of block 1 (double precision fails when kappa*p >> m^2/2E * 1e15). 
6x6 exact-diagonalised with 45 digits, vs standard 3-flavour with the same U."""
import mpmath as mp, numpy as np
mp.mp.dps=45
hc=mp.mpf('1.973269804e-7'); km=1000/hc
d21,d31=mp.mpf('7.50e-5'),mp.mpf('2.509e-3'); dcp=mp.mpf('1.2')*mp.pi
def R(i,j,s2,ph=0):
    t=mp.asin(mp.sqrt(mp.mpf(s2)));M=mp.eye(3)*mp.mpc(1);M[i,i]=M[j,j]=mp.cos(t);M[i,j]=mp.sin(t)*mp.expj(-ph);M[j,i]=-mp.sin(t)*mp.expj(ph);return M
U=R(1,2,.47)*R(0,2,.022,dcp)*R(0,1,.3092); D=[mp.mpf(0),d21,d31]
def P(H,L):
    w,v=mp.eighe(H); return [[abs(sum(v[b,k]*mp.expj(-w[k]*L)*mp.conj(v[a,k]) for k in range(H.rows)))**2 for a in range(3)] for b in range(3)]
def H3(p,V,an):
    u=U.apply(mp.conj) if an else U; V=-V if an else V
    H=u*mp.diag([d/(2*p) for d in D])*u.H; H[0,0]+=V; return H
def H6(p,k,V,an):
    a=U*mp.diag([mp.sqrt((d31-d)*k/2) for d in D]); V=-V if an else V
    if an: a=-a.apply(mp.conj)
    H=mp.zeros(6)*mp.mpc(1); ad=a.H
    for i in range(3):
        H[i,i]=-V/2+(V if i==0 else 0); H[i+3,i+3]=k*p
        for j in range(3): H[i,j+3]=a[i,j]; H[i+3,j]=ad[i,j]
    return H
VE=mp.mpf('7.63e-14')*1.4
S=[("Daya Bay 1.6km nubar",np.linspace(1.8e6,8e6,25),1.6*km,0,True),("KamLAND 180km nubar",np.linspace(1.8e6,8e6,60),180*km,VE,True),
("T2K 295km nu",np.linspace(.2e9,2e9,25),295*km,VE,False),("NOvA 810km nubar",np.linspace(1e9,4e9,25),810*km,VE,True),
("Up-going 12000km nu",np.geomspace(1e9,1e13,60),12000*km,mp.mpf('7.63e-14')*2.5,False)]
for k in ('1e-9','1e-6','1e-4','1e-2'):
    for n,E,L,V,an in S:
        m=0
        for e in E:
            e=mp.mpf(e);A=P(H6(e,mp.mpf(k),V,an),L);B=P(H3(e,V,an),L)
            m=max(m,max(abs(A[i][j]-B[i][j]) for i in range(3) for j in range(3)))
        print(f"kappa={k} {n:24s} max|P_LV-P_std|={mp.nstr(m,2)}")
