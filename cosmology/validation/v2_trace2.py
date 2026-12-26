"""is the 0.67 pp at k=1.3e-4,z=100 and the ~0.1 pp at k~1 from nboltz's momentum/multipole discretisation?  m'->0 relics on the 24-node grid must equal the 1-node massless run"""
import sys; sys.path.insert(0,'../independent_solver'); from nb import *; from concurrent.futures import ProcessPoolExecutor
X=-np.log1p(np.array([100.,10.,0.]))
def job(a):
    n,kw,k=a; M=Model(n,c2=3e-3,**kw); o=M.run(k,X); return gi(o,k,M,X)['Dcb']
C={'massless 1 node':{},"m'=1e-8 eV, 24 nodes, l45":dict(m=1e-8*np.ones(1),ln=45),"m'=1e-8, 32 nodes, l45":dict(m=1e-8*np.ones(1),nq=32,ln=45),'B mean, 24, l26':dict(m=MB,mean=True),'B mean, 24, l45':dict(m=MB,mean=True,ln=45),'B mean, 32, l45':dict(m=MB,mean=True,nq=32,ln=45),'B mean, 24, l90':dict(m=MB,mean=True,ln=90)}
if __name__=='__main__':
    K=[1.3e-4,1e-3,.1,.5,.9]; J=[(n,kw,k) for n,kw in C.items() for k in K]
    with ProcessPoolExecutor(24) as p: r=np.array(list(p.map(job,J))).reshape(len(C),len(K),3)
    print('P response [%] relative to: massless 1 node (rows 2,3), B mean 24 l45 (B rows); columns z=100,10,0 for k=',K)
    for i,n in enumerate(C): b=0 if i<3 else 4; print('%-30s'%n,' | '.join(' '.join('%8.4f'%v for v in 100*((r[i,j]/r[b,j])**2-1)) for j in range(len(K))))
