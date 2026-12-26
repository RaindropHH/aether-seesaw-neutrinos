"""published TT response (Fig.1 of 2005.14705) minus the converged EFTCAMB response = alpha(l) c2 + beta(l) eta (percent); least squares on H1,H2,H3. l=2-350"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # folder cosmology/
import numpy as np
P=np.load(CROOT+'/fit_posteriors/eft/fbP.npy',allow_pickle=True); H=CROOT+'/fit_posteriors/eft/'; S=1296/1820.; X=1440/2023.
def rd(i,x1,l1,x2,l2,y1,v1,y2,v2): q=P[i][3].astype(float); l=l1*(l2/l1)**((q[:,0]-x1*X)/((x2-x1)*X)); return l,v1+(q[:,1]-y1*S)/((y2-y1)*S)*(v2-v1)
lo=(141.6,2,950.,50,440,1.4,675,.8); hi=(1112,100,1921,2000,510,4.,745,0.)
f=lambda i,L,A:np.interp(np.log(L),np.log(rd(i,*A)[0]),rd(i,*A)[1]); L1=np.arange(2,51); L2=np.arange(110,351); L=np.r_[L1,L2]; D=[]
for n,i in (('H1',2),('H2',4),('H3',6)): r=np.r_[f(i,L1,lo)/f(0,L1,lo),f(i+8,L2,hi)/f(8,L2,hi)]-1; D.append(r-np.load(H+'fb_%s_1e-08.npz'%n)['tt'][L-2])
A=np.array([[.004,.01],[.04,.01],[.004,.1]]); c,_,_,_=np.linalg.lstsq(A,np.array(D),rcond=None); res=np.array(D)-A@c; print('rms residual',np.round(100*res.std(1),2),'% ; alpha at l=2,10,20,50,110,200,300,350 (percent for c2=2.5e-3)',np.round(.25*c[0][[0,8,18,48,49,139,239,-1]],3))
al=np.interp(np.arange(2,2501),np.r_[L,420],np.r_[c[0],0.],right=0.); np.savez(H+'alpha.npz',l=np.arange(2,2501),alpha=al,beta=np.interp(np.arange(2,2501),np.r_[L,420],np.r_[c[1],0],right=0))
