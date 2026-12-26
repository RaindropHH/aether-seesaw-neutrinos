"""TT, l=100-2000 (upper right panel) and inset (first peak): published ratio to LCDM against the a=1e-8 and a=1e-2 EFTCAMB runs"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # folder cosmology/
import numpy as np
P=np.load(CROOT+'/fit_posteriors/eft/fbP.npy',allow_pickle=True); H=CROOT+'/fit_posteriors/eft/'; S=1296/1820.; X=1440/2023.
g=np.load(H+'fb_gr.npz')
def rd(i,x1,l1,x2,l2,y1,v1,y2,v2):
    q=P[i][3].astype(float); l=l1*(l2/l1)**((q[:,0]-x1*X)/((x2-x1)*X)); return l,v1+(q[:,1]-y1*S)/((y2-y1)*S)*(v2-v1)
A=(1112,100,1921,2000,510,4.,745,0.); L=np.array([110,130,160,190,220,250,300,350])
f=lambda i:np.interp(L,*rd(i,*A))
print('LCDM published',np.round(f(8),3),'\nours (shape)   ',np.round(g['tt'][L]/g['tt'][220]*np.interp(220,*rd(8,*A)),3))
from numpy import interp
for n,i in (('H1',10),('H2',12),('H3',14)):
    print(n,'published TT%',np.round(100*(f(i)/f(8)-1),1)); 
    for t in ('1e-08','0.01'): z=np.load(H+'fb_%s_%s.npz'%(n,t)); print('   a=%-6s   '%t,np.round(100*z['tt'][L-2],1))
