"""Relic perturbations through E_-=0 and through rho_nu=0, rho_nu+P_nu=0.
A symbolic limits of every coefficient at eps=0 and q->0, and the relic conservation laws from the hierarchy (integrals by parts only, no division by eps).
B line-of-sight solution of the collisionless equation, written here, no hierarchy and no quadrature in common with CLASS (400 momenta, trapezoid):
  Psi_l(tau)=D int dtau' [ -eta' j_l(x) - (k^2 alpha + w theta_u) j_l''(x) ],  x=k int_tau'^tau v,
  with eta', alpha, theta_u from CLASS; compared with CLASS's own delta rho, momentum density, shear of the relics.
C relic conservation laws evaluated from the CLASS output through the crossing. usage: n3_crossing.py B|A"""
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology/class_tests')
from cmpl import *; import sympy as sp; from scipy.special import spherical_jn as jn; from scipy.interpolate import CubicSpline as CS
HI=len(sys.argv)>2  # n3_crossing.py B hi : only the l_max_ncdm=130 check at k=0.05
if sys.argv[1]=='B' and not HI:
    q,a,m,d,H=sp.symbols('q a m d H',positive=True); R=sp.sqrt((d*q/2)**2+a*a*m*m); s=a*a*m*m/(R+d*q/2); e=q-s; v=1+d*s/(2*R); w=s*s*(1+d/2)/(R*q); D=-q/(1+sp.exp(-q)); qF=a*m/sp.sqrt(1+d); Z=sp.simplify
    print('A. q in units of T. eps vanishes at q_F=a m/sqrt(1+d):',Z(sp.nsimplify(e.subs(q,qF)).subs({d:sp.Rational(1,100),m:3,a:2}).evalf(20)))
    for n,f in (('v',v),('w',w),('D w  (force of the frame)',D*w),('D eps/q  (Newtonian gauge force)',D*e/q),('q^2 D eps w  (W0)',q*q*D*e*w),('q^3 w  (S)',q**3*w),('q^2 eps  (rho)',q*q*e),('q^3 v  (P)',q**3*v),('q^3 w^2/v  (streaming)',q**3*w*w/v)):
        g=Z(sp.limit(f,q,0)); num=float(f.subs({d:.01,m:3,a:2}).subs(q,6/1.01**.5)); print('   %-34s q->0: %-28s at eps=0 (a m=6, d=.01): %.5f'%(n,g,num),flush=True)
    print('   identities used: eps v+q w-q = %s ;  d eps/d ln a - (eps - q v) = %s ; dw>=0: w=1-v eps/q -> 1 at eps=0'%(Z((e*v+q*w-q)),Z(a*sp.diff(e,a)-(e-q*v))))
    P0,P1,P2,P3,k,hp,ep,tu=sp.symbols('P0 P1 P2 P3 k hp ep tu'); d0=-k*v*P1+D*(hp/6+w*tu/3); d1=k*v/3*(P0-2*P2)
    print('   d/dtau(eps Psi0) = H(eps-q v)Psi0 - k eps v Psi1 + D eps(h\'/6+w tu/3): residual',Z(H*(e-q*v)*P0+e*d0-(H*(e-q*v)*P0-k*e*v*P1+D*e*(hp/6+w*tu/3))))
    print('   with a^-4<..>: drho\' = -3H(drho+dP) - Flux + (h\'/6)<D eps>a^-4 - W0 theta_u, and int q^2 f0 D eps dq = -int q^2 f0(3 eps+q v)dq: residual of the integrand',Z(sp.diff(q**3*e,q)-q*q*(3*e+q*v)))
    print('   d(k q Psi1)/dtau = k^2 q v (Psi0-2Psi2)/3 -> Mom\' = -4H Mom + k^2[dP-(rho+P)sigma]: no eps at all')
m=sys.argv[1]; ns={'B':1,'A':3}[m]; c2={'B':2.6e-3,'A':3e-4}[m]; ks=[1e-3,1e-2,.05]
p={**COS,**FIT,'output':'tCl,mPk','P_k_max_1/Mpc':.06,'l_max_scalars':200,'k_output_values':','.join(map(str,ks)),'get_perturbations_in_current_gauge':'yes','tol_perturbations_integration':1e-8,'tol_background_integration':1e-11,'perturbations_sampling_stepsize':.01,'radiation_streaming_approximation':3,'ncdm_fluid_approximation':3,'ae_streaming_approximation':0,'l_max_ncdm':20,'l_max_g':20,'l_max_pol_g':20,'N_ncdm':ns,'ae_c2':c2,**{'B':B,'A':A}[m]}
var=[{},{'l_max_ncdm':60}] if m=='B' else [{'l_max_ncdm':40}]
if HI: var=[{'l_max_ncdm':130}]; ks=[.05]; p['k_output_values']='.05'
if m=='A' or HI: p.pop('l_max_scalars'); p['output']='mPk'  # three species: only the k needed
import pickle; cf=TMP+'/n3_%s.pkl'%(m+'hi'*HI)
if os.path.exists(cf): RR=pickle.load(open(cf,'rb'))
else: RR=run([(AE,{**p,**v}) for v in var],2,1); pickle.dump(RR,open(cf,'wb'))
T0=(4/11)**(1/3)*(3.044/3)**.25*2.7255*8.617333262e-5; dl=.01; mu0={'B':.1,'A':0.}[m]; M=np.sqrt(dl/2*(mu0+2.509e-3-np.array([0,7.388e-5,2.509e-3])))/T0; M=np.array([M.mean()]) if ns==1 else M
Q=np.linspace(1e-3,24,400); f0=1/(np.exp(Q)+1); Dq=-Q/(1+np.exp(-Q)); wq=np.full(400,Q[1]-Q[0]); wq[[0,-1]]/=2; nrm=1/(3*7*np.pi**4/120)*3/ns  # massless: sum over species of int q^3 f0 = 1
def disp(a,Mi): b=dl*Q/2; R=np.sqrt(b*b+(a*Mi)**2); s=(a*Mi)**2/(R+b); return Q-s,1+dl*s/(2*R),s*s*(1+dl/2)/(R*Q)
for r,vv in zip(RR,var):
    if 'error' in r: print(r['error']); continue
    print('B/C.',m,'c2=%g'%c2,vv or 'l_max_ncdm=20','time %.0fs'%r['time']); zb=r['bg_z']; u=zb<1e7; xb=-np.log1p(zb[u]); lH=CS(xb,np.log(r['bg_H [1|Mpc]'][u])); nur=sum(r['bg_(.)p_ncdm[%d]'%i] for i in range(ns)); r4=(3*nur*np.exp(-4*np.log1p(zb)))[0 if zb[0]>zb[-1] else -1]
    rn=CS(xb,sum(r['bg_(.)rho_ncdm[%d]'%i] for i in range(ns))[u]); pn=CS(xb,nur[u]); Wb=CS(xb,r['bg_(.)W_ae'][u]); zz=np.geomspace(1.05,300,200000); 
    y=rn(-np.log(zz)); z1=zz[np.where(np.diff(np.sign(y)))[0]][0]-1; y=y+pn(-np.log(zz)); s=np.where(np.diff(np.sign(y)))[0]; z2=zz[s][0]-1 if len(s) else -1; print('   rho_nu=0 at z=%.2f, rho_nu+P_nu=0 at z=%.2f'%(z1,z2))
    for i,k in enumerate(ks):
        g=lambda n:r[f'p{i}_{n}']; t0=g('tau [Mpc]'); kp=np.r_[True,np.diff(t0)>0]; t=t0[kp]; G=lambda n:g(n)[kp]; al=np.log(G('a')); col=lambda n:CS(t,G(n))
        # fine uniform-phase grid, prepended by the early power laws
        n0=300; tt=np.concatenate([np.linspace(0,t[0],n0,endpoint=False),np.unique(np.concatenate([np.geomspace(t[0],t[-1],6000),np.arange(t[0],t[-1],min(.25/k,(t[-1]-t[0])/6000))]))]); lo=tt<t[0]; S=lambda n,pw:np.where(lo,G(n)[0]*(tt/t[0])**pw,col(n)(np.maximum(tt,t[0])))
        et,ka,tu=S('eta_prime',1),k*k*S('alpha',1),S('theta_ae_syn',3); aa=np.where(lo,np.exp(al[0])*tt/t[0],np.exp(CS(t,al)(np.maximum(tt,t[0])))); aa[0]=1e-30; dt=np.r_[0,np.diff(tt)]
        tr=np.r_[dt[1:]/2,0]+dt/2
        zs=np.array([1100,300,100,60,z1*1.02 if z1>0 else 5,z1*.98,z2 if z2>0 else 1.,20 if m=='B' else .5,5 if m=='B' else .2,.02]); zs=zs[zs>0]; js=[np.argmin(abs(aa*(1+zx)-1)) for zx in zs]; out=np.zeros((len(js),4)); sc=np.zeros((len(js),3)); sP=np.zeros(len(js))
        for Mi in M:
            E,V,W=np.array([disp(x,Mi) for x in aa]).transpose(1,0,2); X=np.cumsum(k*(V+np.vstack([V[:1],V[:-1]]))/2*dt[:,None],0)
            for ij,j in enumerate(js):
                x=X[j]-X[:j+1]; wt=tr[:j+1].copy(); wt[-1]=dt[j]/2; so=et[:j+1,None]; sq=ka[:j+1,None]+W[:j+1]*tu[:j+1,None]
                j0,j1,j2=jn(0,x),jn(1,x),jn(2,x); xs=np.maximum(x,1e-4); dd0=-j0+2*j1/xs; dd0[x<1e-3]=-1/3; dd1=-j1+2*j2/xs; j3=jn(3,x)
                dd2=(6/(xs*xs)-1)*j2-2/xs*(2/xs*j2-j3); dd2[x<1e-2]=2/15
                P=[Dq*np.einsum('i,ij->j',wt,-so*jl-sq*ddl) for jl,ddl in((j0,dd0),(j1,dd1),(j2,dd2))]; c=nrm*wq*Q*Q*f0; out[ij]+=[(c*E[j]*P[0]).sum(),k*(c*Q*P[1]).sum(),2/3*(c*Q*V[j]*P[2]).sum(),(c*Q*V[j]*P[0]).sum()/3]; sc[ij]+=[(c*abs(E[j]*P[0])).sum(),k*(c*Q*abs(P[1])).sum(),2/3*(c*Q*V[j]*abs(P[2])).sum()]; sP[ij]+=(c*Q*V[j]*abs(P[0])).sum()/3
        tj=tt[js]; lj=np.log(aa[js]); pi=[CS(xb,r['bg_(.)p_ncdm[%d]'%s][u]) for s in range(ns)]; cl=np.zeros((len(js),3)); f=r4*np.exp(-4*lj)
        for s in range(ns): P0=pi[s](lj); cl+=np.array([col('delta_ncdm[%d]'%s)(tj)*3*P0,col('theta_ncdm[%d]'%s)(tj)*4*P0,col('shear_ncdm[%d]'%s)(tj)*4*P0]).T/f[:,None]
        print('   k=%g: z, then a^4[delta rho, momentum density/k, (rho+P)sigma] by line of sight; (CLASS-LOS)/<|integrand|> at the same z'%k)
        for zx,o,c,sc in zip(zs,out,cl,sc): print('     z=%-7.4g %10.3e %10.3e %10.3e | %8.1e %8.1e %8.1e'%(zx,o[0],o[1]/k,o[2],*((c-o[:3])/sc)))
        # conservation
        a_=np.exp(al); H=a_*np.exp(lH(al)); drho=sum(G('delta_ncdm[%d]'%s)*3*pi[s](al) for s in range(ns)); mom=sum(G('theta_ncdm[%d]'%s)*4*pi[s](al) for s in range(ns)); W0=Wb(al); c2k=c2*(k*k+3*(H*H-H*H*(1+lH(al,1)))); hp,th=G('h_prime'),G('theta_ae_syn'); Fm=((c2k-3*a_*a_*W0)*th+c2*k*k*hp/2)/(3*a_*a_)
        # dP of the relics is not printed: use the energy law to get it and compare with the LOS value
        dd=CS(np.log(t),drho)(np.log(t),1)/t; RP=(rn(al)+pn(al)); dP=-(dd+RP*hp/2+mom+Fm+W0*th)/(3*H)-drho; dPl=CS(t,dP)(tj)/f; print('     relic energy law: dP needed by drho\'+3H(drho+dP)+(rho+P)h\'/2+Flux+W0 theta_u=0 (CLASS) minus dP (LOS), same z, over <|q v Psi0|>/3: '+' '.join('%.0e'%x for x in (dPl-out[:,3])/np.array(sP)))
