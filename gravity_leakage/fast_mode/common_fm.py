"""Limits for the two allowed kinds of aether: khronon ('khr') and general vector with fast spin-1 mode (c1 given).  Matter part unchanged (../final/common.py)."""
import sys; sys.dont_write_bytecode=True; sys.path[:0]=[__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/final',__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/fast_mode']
from common import *; import common
from c13_sphere import grad,kin1,khr1
C2={'A':2.803e-4,'B':2.470e-3}                                  # khronon bounds, cosmology/final/final_numbers.json
C1MIN={'A':2.9e-5,'B':3.5e-4}
kE=lambda l,t:1/(6*l)-2/(3*t)-(12*l**4+12*l**3*t-8*l**2*t**2+7*l*t**3+7*t**4)/(10*l**3*t**3*(l+t))
def k13(reg,l,t=None):          # t=None: khronon
    if t is None: return {'energy':(5*l*l-21)/(30*l**3),'sphere':grad(l)-khr1(l),'k':-l/3-3/(5*l)}[reg]
    return {'energy':kE(l,t),'sphere':grad(l,t)-kin1(l,t),'k':-l/3+4*t/3-3/(5*l)-12/(5*t)+8/(5*(l+t))}[reg]
_x=np.log([.103,.142,.357,.405,1.]); _y=np.log([1.40,1.50,1.81,1.86,2.45])                      # strong_fast.out, coupled LL/TT channel
def ksc2(c2,c14,c1=None):       # wave number; coefficient from strong_fast.py
    if c1 is None: f=np.sqrt(4*np.pi)
    else: r=c1/c2; f=np.minimum(np.sqrt(16*np.pi/np.abs(9.71/np.minimum(r,1.)-4)),np.exp(np.interp(np.log(r),_x,_y)))
    return M*c14**.75*c2**-.25*f
def lamc13(k): return M*np.sqrt(16*np.pi**2*(C13P if k>0 else C13M)/abs(k))
def lims2(case,c2,d,cc,c14=2e-7,xi=0.,c1=None,eta=None,NS=3):
    a,b,_=coef2(case,c2,c14,xi,1.,eta); s=np.sign(lowE(1e10,a,b)); o={}; l=s0(c2,c14); t=None if c1 is None else np.sqrt(c1/c14); S=2*d*NS/6
    o['flav']=top(lambda L:abs(lowE(L,a,b)[0]),cc); o['face']=top(lambda L:abs(lowE(L,a,b)[0]),2e-31)
    o['egam']=top(lambda L:abs(lowE(L,a,b)[1]),C6 if s[1]>0 else 3e-20); o['nue']=top(lambda L:max(-lowE(L,a,b)[2],0),9e-22)
    ks=[k13(r,l,t)+S for r in (('energy','sphere') if case=='sym' else ('k',))]; o['k13']=max(ks,key=lambda q:1/lamc13(q)); o['c13']=lamc13(o['k13'])
    o['ksc']=float(ksc2(c2,c14,c1)); o['kVF'],o['kSF']=a,b; return o
CASES=[('sym',None,'(i)'),('k',None,'(ii)'),('eta',None,'(iii) c2'),('eta',.01,'(iii) d'),('full',None,'(iv)')]
KIND=lambda n:[('khronon',None),('vector c1min',C1MIN[n]),('vector c1=c2',C2[n])]
