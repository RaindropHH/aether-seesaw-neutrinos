"""Full aether (u_i free, u_0=sqrt(1+u_i u_i)), c13=0, flat metric. 00->00 scalar amplitude with scalar+vector exchange, depending on c1."""
from strong import mul,add,sc
from mpmath import mp,mpf,mpc,matrix
mp.dps=40; g=[1,-1,-1,-1]
def lag(legs,c1,c14,c2):
    n=len(legs); K={S:[sum((legs[i][0][m] for i in range(n) if S>>i&1),mpf(0)) for m in range(4)] for S in range(1<<n)}
    d=lambda m,A:{S:(-1j*K[S][0] if m==0 else 1j*K[S][m])*x for S,x in A.items() if S}
    u=[None]+[{1<<i:mpc(legs[i][1][j]) for i in range(n)} for j in range(3)]
    e=add(*[mul(u[j],u[j]) for j in (1,2,3)])
    u[0]=add({0:mpc(1)},sc(mpf(1)/2,e),sc(-mpf(1)/8,mul(e,e)))
    div=add(*[sc(g[m],d(m,u[m])) for m in range(4)])
    a=[add(*[sc(g[l],mul(u[l],d(l,u[m]))) for l in range(4)]) for m in range(4)]
    a2=add(*[sc(g[m],mul(a[m],a[m])) for m in range(4)])
    F2={}
    for i in range(4):
        for j in range(i+1,4):
            f=add(d(i,u[j]),sc(-1,d(j,u[i]))); F2=add(F2,sc(2*g[i]*g[j],mul(f,f)))
    c4=c14-c1
    return add(sc(-c1/4,F2),sc(-c4/2,a2),sc(-c2/2,mul(div,div)))
def run(k1,k2,phi,c1,c14,c2):
    k1=[mpf(x) for x in k1];k2=[mpf(x) for x in k2]; nm=lambda v:mp.sqrt(sum(x*x for x in v))
    P=[a+b for a,b in zip(k1,k2)]; W=nm(k1)+nm(k2); n=[mp.sin(phi[0])*mp.cos(phi[1]),mp.sin(phi[0])*mp.sin(phi[1]),mp.cos(phi[0])]
    r=(W*W-nm(P)**2)/(2*(W-sum(a*b for a,b in zip(P,n)))); k3=[r*x for x in n]; k4=[a-b for a,b in zip(P,k3)]
    s=mp.sqrt(c2/c14); L=[]
    for sg,v in zip((1,1,-1,-1),(k1,k2,k3,k4)): L.append(([sg*s*nm(v)]+[sg*x for x in v],[1j*sg*x/nm(v) for x in v]))
    E=[[1,0,0],[0,1,0],[0,0,1]]
    V4=lag(L,c1,c14,c2)[15]; ex=[]
    for (a,b,c_,d_) in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        q=[L[a][0][m]+L[b][0][m] for m in range(4)]; mq=[-x for x in q]
        V=matrix([lag([L[a],L[b],(mq,x)],c1,c14,c2)[7] for x in E]); U=matrix([lag([L[c_],L[d_],(q,x)],c1,c14,c2)[7] for x in E])
        KK=matrix(3,3)
        for i in range(3):
            for j in range(3): KK[i,j]=lag([(mq,E[i]),(q,E[j])],c1,c14,c2)[3]
        # L2 = u_i(-q) K u_j(q); field eq with sources V u(-q)+U u(q)
        ex.append(-(V.T*mp.inverse(KK)*U)[0])
    # normalisation: L2 for unit-longitudinal u: (c14 w^2 - c2 k^2)|u|^2  -> canonical amplitude 1/sqrt(c14)
    nrm=c14**2*s**3*mp.sqrt(c2)/c14**mpf(1.5)
    return [mp.nstr((x/nrm).real,6) for x in [V4]+ex+[V4+sum(ex)]]
if __name__=='__main__':
    c2=mpf('2.8e-4')
    print('contact, s,t,u exch, total; units k^2/M^2 c2^.5 c14^-1.5')
    for c14 in (mpf('2e-7'),mpf('2e-9')):
        for f,nmf in ((mpf('1.01'),'c1=1.01 c14'),(mpf('100'),'c1=100 c14'),(c2/c14,'c1=c2'),(mpf(10)**9,'c1->oo')):
            for ph in ((0.4,0.3),(1.2,0.8)):
                print(mp.nstr(c14,2),nmf,ph,run([0,0,1],[mpf('.3'),0,-.9],ph,f*c14,c14,c2))
