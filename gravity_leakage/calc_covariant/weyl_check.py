from matter import *
import random; random.seed(5); R=lambda: sp.Rational(random.randint(-30,30),7)
k=sp.Matrix([R(),R(),R(),R()])
for t in range(3):
    s=R()+9; p=sp.Matrix([5,0,3,4])*s if t<2 else sp.Matrix([13,5,0,12])*s
    S=lambda F: sp.nsimplify((F(k)+F(-k))/2)
    print('p=',list(p),' xi=0:',S(lambda K:total(scalar(eta,p,K))),' xi=1/6:',S(lambda K:total(scalar(eta,p,K,sp.Rational(1,6)))),
      ' fermion:',S(lambda K:total(fermion(eta,p,K))),' |k2|=',dot(k,k))
