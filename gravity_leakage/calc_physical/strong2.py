from strong import *
import random
def run(k1,k2,phi,c14,c2):
    """generic on-shell 2->2, w=s|k|; k3 = r*n, solve |k3|+|P-k3|=|k1|+|k2|"""
    k1=[mpf(x) for x in k1];k2=[mpf(x) for x in k2]; nm=lambda v:mp.sqrt(sum(x*x for x in v))
    P=[a+b for a,b in zip(k1,k2)]; W=nm(k1)+nm(k2); n=[mp.sin(phi[0])*mp.cos(phi[1]),mp.sin(phi[0])*mp.sin(phi[1]),mp.cos(phi[0])]
    Pn=sum(a*b for a,b in zip(P,n)); r=(W*W-nm(P)**2)/(2*(W-Pn))
    k3=[r*x for x in n]; k4=[a-b for a,b in zip(P,k3)]
    s=mp.sqrt(c2/c14); sg=[1,1,-1,-1]
    ks=[[g*s*nm(v)]+[g*x for x in v] for g,v in zip(sg,(k1,k2,k3,k4))]
    V4=lag(ks,c14,c2)[15]; ex=[]
    for (a,b,c_,d_) in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        q=[ks[a][m]+ks[b][m] for m in range(4)]
        V=lag([ks[a],ks[b],[-x for x in q]],c14,c2)[7]; U=lag([ks[c_],ks[d_],q],c14,c2)[7]
        q2=q[1]**2+q[2]**2+q[3]**2
        ex.append(-V*U/(q2*(c14*q[0]**2-c2*q2)))
    Z=mpf(1)
    for v in (k1,k2,k3,k4): Z*=mp.sqrt(c14)*nm(v)
    nrm=Z*s**3*mp.sqrt(c2)/c14**mpf(1.5)
    return [mp.nstr((x/nrm).real,6) for x in [V4]+ex+[V4+sum(ex)]]
if __name__=='__main__':
    print('columns: contact, s, t, u exchange, total ; units k^2/M^2 * c2^.5 c14^-1.5')
    for c14,c2 in ((mpf('2e-7'),mpf('2.8e-4')),(mpf('2e-9'),mpf('2.8e-4'))):
        for e in (mpf('1e-6'),mpf('0.3')):
            for ph in ((0.4,0.3),(1.2,0.8),(2.0,2.2)):
                print(mp.nstr(c14,2),'P/k~',mp.nstr(e,2),ph,run([0,0,1],[e,0,-1+e/3],ph,c14,c2))
