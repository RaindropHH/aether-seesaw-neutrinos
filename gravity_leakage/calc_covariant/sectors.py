"""Sector split of the speed-difference integrand (q=1).  Compare with Pospelov-Shang arXiv:1010.5249 Eq.(52):
d(c^2)_ph-d(c^2)_sc = -(2/3)<hTT hTT> + (1/3) k^2 <v v>/(w^2-k^2)+spin0, with <vv>=-2/k^2 and hence (same normalisation) <hTT hTT>=-4/(w^2-k^2):
tensor:vector = -4."""
from integrand import *
sub={c3:-c1,c4:c14-c1,g0:1,g1:1,be:1}
Kq=quad(L).subs(sub).subs(q,1); W=-2*inverse(Kq)
i11,i12,i22=ix(['h11','h12','h22'])
# tensor part: h11=-h22=a: <aa>=(W11+W22-2W12)/4 ; isotropic part b=(h11+h22)/2 
def split(W):
    T=sp.zeros(13);V_=sp.zeros(13);S=sp.zeros(13)
    aa=sp.cancel((W[i11,i11]+W[i22,i22]-2*W[i11,i22])/4)
    T[i11,i11]=T[i22,i22]=aa;T[i11,i22]=T[i22,i11]=-aa;T[i12,i12]=W[i12,i12]
    for a in ix(BLOCKS['V1'])+ix(BLOCKS['V2']):
        for b in ix(BLOCKS['V1'])+ix(BLOCKS['V2']): V_[a,b]=W[a,b]
    S=(W-T-V_); return {'T':T,'V':V_,'S':S}
print('tensor <h12h12>, <aa>:',sp.factor(W[i12,i12]),sp.factor(sp.cancel((W[i11,i11]+W[i22,i22]-2*W[i11,i22])/4)))
e,r=sp.symbols('e r',positive=True)
for n,Ws in split(W).items():
    g=I('g','v2',Ws)
    for s in 'Hf':
        f=sp.expand((I(s,'v2',Ws)-g).subs(K2,w**2-1))
        for m in ((0,1,2) if s=='H' else (0,)):
            x=sp.factor(sp.cancel(sp.together(f.coeff(xi,m))))
            print(n,s,f'xi^{m}',x,'| GR:',sp.factor(sp.limit(sp.cancel(x.subs({c2:e*r,c14:e})),e,0)) if x!=0 else 0,flush=True)
