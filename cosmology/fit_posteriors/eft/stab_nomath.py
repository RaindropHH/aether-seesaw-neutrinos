"""which (lambda-1, eta) does the default stability module of EFTCAMB accept?"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/eftcamb'); import camb,json
g=[1e-13,1e-11,1e-9,1e-7,1e-5,1e-4,1e-3,1e-2,.05]; O={}
for l in g:
    r=''
    for e in g:
        try: p=camb.set_params(H0=68.,ombh2=.0224,omch2=.118,mnu=0.,nnu=3.044,num_massive_neutrinos=0,tau=.055,As=2.1e-9,ns=.967,EFTflag=4,FullMappingEFTmodel=1,Horava_lambda=l,Horava_eta=e,Horava_xi=0.,EFT_ghost_stability=False,EFT_gradient_stability=False); camb.get_background(p); r+=' ok'
        except Exception as x: r+=' --'; O['%g,%g'%(l,e)]=repr(x)[:200]
    print('lambda-1=%-6g'%l,r,flush=True)
print(list(O.items())[:2])
