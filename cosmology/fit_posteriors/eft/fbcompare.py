"""published Fig.1 curves (ratio to their LCDM curve) against EFTCAMB runs with different switch-on times"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # folder cosmology/
import numpy as np,json,glob
P=np.load(CROOT+'/fit_posteriors/eft/fbP.npy',allow_pickle=True); Y=1296/1820.; H=CROOT+'/fit_posteriors/eft/'
def rd(i,lmax,y1,v1,y2,v2):
    q=P[i][3].astype(float); l=2*np.exp((q[:,0]-100.8)/575.4*np.log(lmax/2)); v=v1+(q[:,1]-y1*Y)/((y2-y1)*Y)*(v2-v1); o=np.argsort(l); return l[o],v[o]
tl=np.array([2,3,5,8,10,15,20,30,40,50]); pl=np.array([2,5,10,30,50,100,200,400]); O={}
g=lambda i,L,a:np.interp(np.log(L),np.log(rd(i,*a)[0]),rd(i,*a)[1]); T=(50,440,1.4,675,.8); PP=(1000,862,1.,1199,0.)
print('LCDM low-l TT (10^3 muK^2)',np.round(g(0,tl,T),3)); 
for n,i,j in (('H1',2,18),('H2',4,20),('H3',6,22)):
    a=100*(g(i,tl,T)/g(0,tl,T)-1); b=100*(g(j,pl,PP)/g(16,pl,PP)-1); O[n]={'published TT':a.tolist(),'published pp':b.tolist()}; print(n,'PUBLISHED      TT%',np.round(a,1),' phiphi%',np.round(b,1))
    for t in ('0.01','0.003','0.001','0.0003','0.0001','1e-05','1e-08'):
        try: z=np.load(H+'fb_%s_%s.npz'%(n,t))
        except FileNotFoundError: continue
        A=100*z['tt'][tl-2]; B=100*z['pp'][pl-2]; O[n][t]=dict(TT=A.tolist(),pp=B.tolist()); print(n,'on at a=%-6s  TT%%'%t,np.round(A,1),' phiphi%',np.round(B,1))
json.dump(dict(ell_TT=tl.tolist(),ell_pp=pl.tolist(),**O),open(H+'fbcompare.json','w'),indent=1)
