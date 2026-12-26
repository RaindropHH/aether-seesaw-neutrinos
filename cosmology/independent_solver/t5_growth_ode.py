"""growth from z=100 to 0, k>>H: d(a H d' )... delta''+H delta'=1.5 H100^2 wm/a delta (G_N) against the background of G_cosmo. Neither code used except H."""
from nb import *
E0=np.load('../setup/eftcamb_out/lcdm_eftflag0.npz')
def ode(c2):
    g=1+1.5*c2; wm=.14237; wr=OG*(1+7/8*(4/11)**(4/3)*NEFF); wL=g*.6736**2-wm-wr; H=lambda x:np.sqrt((wm*np.exp(-3*x)+wr*np.exp(-4*x)+wL)/g)   # H/H100
    f=lambda x,y:[y[1],-(2+(-1.5*(wm*np.exp(-3*x)+4/3*wr*np.exp(-4*x))/g)/H(x)**2)*y[1]+1.5*wm*np.exp(-3*x)/H(x)**2*y[0]]
    p=(-1+np.sqrt(1+24/g))/4; r=solve_ivp(f,(-np.log(3001.),0),[1,p*.75],rtol=1e-10,atol=1e-12,t_eval=[-np.log(101.),-np.log(11.),0]).y[0]; return r
w0=ode(0.); print('P(k) ratio-1 [%] normalised at z=100;  z=10, z=0:  ODE | EFTCAMB k=.05,.2 | mine k=.05,.2')
for c2 in (1e-3,2.4e-3,1e-2):
    w=ode(c2)/w0; w=100*((w/w[0])**2-1); E=np.load('../setup/eftcamb_out/horava_c2_%.1e_c14_2e-07.npz'%c2); q=E['pk']/E0['pk']; q=q/q[3]; j=[np.argmin(abs(E['k_h']*.6736-k)) for k in (.05,.2)]
    M,G=Model(c2=c2),Model(); x=-np.log1p(np.array([100.,10,0])); m=[]
    for k in (.05,.2): r=(gi(M.run(k,x),k,M,x)['Dcb_cdm']/gi(G.run(k,x),k,G,x)['Dcb_cdm'])**2; m.append(100*(r/r[0]-1))
    print(c2,'z=10: %.3f |'%w[1],100*(q[2][j]-1),'|',m[0][1],m[1][1],'  z=0: %.3f |'%w[2],100*(q[0][j]-1),'|',m[0][2],m[1][2])
