import sympy as sp
l,x,e=sp.symbols('lambda xi eta')
a1=4*(2*x-e-2); a2=-(e-2*x+2)*(e*(2*l-1)+l*(3-4*x)+2*x-1)/((l-1)*(e-2*x))
print('alpha1 at xi=1:',sp.simplify(a1.subs(x,1))); print('alpha2 at xi=1:',sp.factor(a2.subs(x,1)))
f=sp.lambdify((l,x,e),a2)
for c2 in (2.8e-4,2.4e-3): print(c2,'alpha2 =',f(1+c2,1.,2e-7))
# Oost et al. (3.21)
for c2 in (2.8e-4,2.4e-3):
    c14=2e-7; print('aether formula', c14*(c14+2*c2*c14-c2)/(c2*(2-c14)))
