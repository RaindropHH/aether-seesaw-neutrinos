"""Independent check of the 95% limit on c2=lambda-1 with the public 2019 EFTCAMB binary. Own ini, own background, own likelihoods, no emulator:
for each c2 the 7 other parameters are fitted with direct runs (linear response, rebased on the new best fit), then the profile chi2 and the Laplace volume
give the posterior in log10 c2 (flat prior -13 to 0.1). eta=c2/20. Data: Plik-lite TTTEEE, low-l TT (Gaussianised), low-l EE (SimAll table), PR3 lensing (CMB-marginalised),
Pantheon as Omega_m=0.298+-0.022 on the shape of H(z), DES Y1 as S8=0.783+-0.023, Omega_m=0.264+-0.0255 (correct numbers of cosmology/). No BK15."""
import numpy as np,subprocess,os,sys,tempfile,shutil,json,re
from scipy.integrate import quad; from scipy.optimize import brentq,minimize; from scipy.interpolate import InterpolatedUnivariateSpline as IUS
from scipy.io import FortranFile; from scipy.linalg import cho_factor,cho_solve
from multiprocessing.pool import ThreadPool
R=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/'; SRC=R+'review_response/published_limit/public_code/src_c08ea08'; DAT=R+'cosmology/packages/data/'
H=os.path.dirname(os.path.abspath(__file__)); NT=int(os.environ.get('NP','8'))
def Ffac(c2,eta): return (1-eta/2)/(1+1.5*c2)
OG=2.4728e-5; OR=OG*(1+3.046*7/8*(4/11)**(4/3))   # omega_gamma for 2.7255 K; massless nu
def thetaMC(H0,ob,oc,c2,eta):
    h2=(H0/100)**2; om=ob+oc; F=Ffac(c2,eta); zs=1048*(1+.00124*ob**-.738)*(1+.0783*ob**-.238/(1+39.5*ob**.763)*om**(.560/(1+21.1*ob**1.81))); a_=1/(1+zs)
    E=lambda a: np.sqrt(F*(om*a+OR)+(h2-F*(om+OR))*a**4)   # a^2 H/(100)
    rs=quad(lambda a:1/E(a)/np.sqrt(3*(1+3e4*a*ob)),0,a_,epsrel=1e-8)[0]; D=quad(lambda a:1/E(a),a_,1,epsrel=1e-8)[0]; return 100*rs/D
def H0_of(th,ob,oc,c2,eta): return brentq(lambda h:thetaMC(h,ob,oc,c2,eta)-th,50,95,xtol=1e-6)
def camb(p,c2,eta,ton,extra='',lmax=2658,kmax=14000,acc=1):
    KW=dict(lmax=lmax,kmax=kmax,acc=acc)
    th,ob,oc,lA,ns,tau=p[:6]; H0=H0_of(th,ob,oc,c2,eta); d=tempfile.mkdtemp()
    open(d+'/p.ini','w').write(f"""output_root={d}/o
EFTflag=4
FullMappingEFTmodel=1
HoravaSolarSystem=F
Horava_xi=0
Horava_lambda={c2!r}
Horava_eta={eta!r}
EFT_mathematical_stability=F
EFT_physical_stability=F
EFT_additional_priors=T
EFTCAMB_turn_on_time={ton}
get_transfer=T
do_nonlinear=2
halofit_version=4
l_max_scalar={KW['lmax']}
k_eta_max_scalar={KW['kmax']}
accuracy_boost={KW['acc']}
ombh2={ob}
omch2={oc}
omnuh2=0
hubble={H0}
helium_fraction=0.2454
massless_neutrinos=3.046
nu_mass_eigenstates=0
massive_neutrinos=0
scalar_amp(1)={np.exp(lA)*1e-10}
scalar_spectral_index(1)={ns}
re_optical_depth={tau}
re_delta_redshift=0.5
transfer_high_precision=T
number_of_threads=1
{extra}
DEFAULT({SRC}/params.ini)
""")
    q=subprocess.run([SRC+'/camb',d+'/p.ini'],capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='1',OMP_STACKSIZE='64M'),cwd=SRC,timeout=1500)
    try:
        L=np.loadtxt(d+'/o_lensedCls.dat'); P=np.loadtxt(d+'/o_lenspotentialCls.dat'); n=2600; o={}
        for k,c in dict(tt=1,ee=2,te=4).items(): o[k]=np.pad(np.r_[0,0,L[:n-2,c]],(0,n))[:n]
        o['pp']=np.pad(np.r_[0,0,P[:n-2,5]],(0,n))[:n]; o['s8']=float(re.findall(r'sigma8 \(all matter\)\s*=\s*([\d.E+-]+)',q.stdout)[-1]); o['H0']=H0; o['om']=(ob+oc)/(H0/100)**2; o['F']=Ffac(c2,eta)
    except Exception as e: raise RuntimeError(repr(e)+q.stdout[-800:]+q.stderr[-300:])
    finally: shutil.rmtree(d)
    return o
class Lik:
    def __init__(s):
        D=DAT+'planck_2018_pliklite_native/'; b0=np.loadtxt(D+'blmin.dat').astype(int)+30; b1=np.loadtxt(D+'blmax.dat').astype(int)+30; w=np.r_[np.zeros(30),np.loadtxt(D+'bweight.dat')]; X=np.loadtxt(D+'cl_cmb_plik_v22.dat')[:,1]
        C=FortranFile(D+'c_matrix_plik_v22.dat').read_reals(float).reshape(613,613); C=np.tril(C)+np.tril(C,-1).T
        ell=np.arange(2600); M=np.zeros((215,2600))
        for i in range(215): r=np.arange(b0[i],b1[i]+1); M[i,r]=w[r]*2*np.pi/(r*(r+1.))
        s.M=M; s.X=X; s.iC=np.linalg.inv(C)
        s.EE=np.loadtxt(DAT+'planck_2018_lowE_native/prob_table.txt')
        D=DAT+'planck_2018_lowT_native/'; s.lc=np.linalg.inv(np.loadtxt(D+'cov.txt')[:28,:28]); s.lm=np.loadtxt(D+'mu.txt')[:28]; a,b=np.loadtxt(D+'cl2x_1.txt'),np.loadtxt(D+'cl2x_2.txt'); s.sp=[IUS(a[:,i],b[:,i]) for i in range(28)]
        s.off=0; s.off=s.lowT(np.loadtxt(D+'mu_sigma.txt')[:28])
        D=DAT+'planck_supp_data_and_covmats/lensing/2018/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8'; s.lb=np.loadtxt(D+'_bandpowers.dat')[:,4]; s.ic=np.linalg.inv(np.loadtxt(D+'_CMBmarged_cov.dat')[-9:,-9:] if np.loadtxt(D+'_CMBmarged_cov.dat').shape[0]==9 else np.loadtxt(D+'_CMBmarged_cov.dat')); s.f0=np.loadtxt(D+'_CMBmarged_lensing_fiducial_correction.dat')[:,1]
        s.W=np.zeros((9,2600)); 
        for i in range(9):
            q=np.loadtxt(D+'_window/window%d.dat'%(i+1)); s.W[i,q[:,0].astype(int)]+=q[:,1]
            q=np.loadtxt(D+'_CMBmarged_lens_delta_window/window%d.dat'%(i+1)); l=q[:,0].astype(int); k=l<2600; s.W[i,l[k]]+=q[k,1]   # sparse rows (dL=10): weights already include the spacing
    def lowT(s,t):
        x=np.array([f(c) for f,c in zip(s.sp,t)]); d=np.array([f.derivative()(c) for f,c in zip(s.sp,t)]); y=x-s.lm; return -2*(-.5*y@s.lc@y+np.log(np.abs(d)).sum())-s.off
    def parts(s,o,Ap):
        th=np.r_[s.M@o['tt'],s.M[:199]@o['te'],s.M[:199]@o['ee']]/Ap**2; r=th-s.X; i=o['ee'][2:30]/Ap**2/1e-4; j=np.clip(i,1,2997); k=j.astype(int); f=j-k; a=np.arange(28)
        y=s.W@o['pp']-s.f0-s.lb; S8=o['s8']*np.sqrt(o['om']/.3)
        return dict(plik=r@s.iC@r,lowE=-2*((1-f)*s.EE[k,a]+f*s.EE[k+1,a]).sum(),lowT=s.lowT(o['tt'][2:30]/Ap**2),lens=y@s.ic@y,sn=((o['F']*o['om']-.298)/.022)**2,des=((S8-.783)/.023)**2+((o['om']-.264)/.0255)**2,cal=((Ap-1)/.0025)**2)
LK=Lik(); SC=np.array([3e-4,1.5e-4,1.2e-3,.015,.004,.0075,.0025]); P0=np.array([1.04105,.02242,.1183,3.05,.969,.057,1.])
KEY=('tt','ee','te','pp')
def lin(b,D,u):   # b: spectra at the base; D: relative (te: absolute) response per SC; u: offsets
    o={k:(b[k]*np.exp(np.tensordot(u[:6],D[k],1)) if k!='te' else b[k]+np.tensordot(u[:6],D[k],1)) for k in KEY}
    for k in ('s8','om'): o[k]=b[k]*np.exp(u[:6]@D[k])
    o['F']=b['F']; return o
def fit(b,D,p):
    f=lambda u: sum(LK.parts(lin(b,D,u),p[6]+u[6]*SC[6]).values()) if p[5]+u[5]*SC[5]>.012 else 1e6
    r=minimize(f,np.zeros(7),method='BFGS',options=dict(gtol=1e-3)); u=r.x; h=.15; I=np.eye(7)*h; F0=f(u); Hs=np.array([[(f(u+I[i]+I[j])-f(u+I[i]-I[j])-f(u-I[i]+I[j])+f(u-I[i]-I[j]))/(4*h*h) for j in range(7)] for i in range(7)])
    return u,F0,np.linalg.slogdet(Hs/2)[1]
if __name__=='__main__':
    tons=[float(a) for a in sys.argv[1].split(',')]; grid=[float(a) for a in sys.argv[2].split(',')]; rat=float(sys.argv[3]) if len(sys.argv)>3 else 20.; nit=2
    pool=ThreadPool(NT); f=H+'/deriv.npz'
    if not os.path.exists(f):
        J=[P0]+[P0+s*SC*np.eye(7)[i] for i in range(6) for s in (1,-1)]; O=pool.map(lambda p:camb(p,1e-9,1e-9,1e-2),J,chunksize=1); D={}
        for k in KEY+('s8','om'): D[k]=np.array([(O[1+2*i][k]-O[2+2*i][k])/2 if k=='te' else np.nan_to_num(np.log(np.where(np.array(O[1+2*i][k])>0,O[1+2*i][k],1))-np.log(np.where(np.array(O[2+2*i][k])>0,O[2+2*i][k],1)))/2 for i in range(6)])
        np.savez(f,**D)
    D=dict(np.load(f))
    def prof(a):
        ton,c2=a; e=max(c2/rat,1e-13); p=P0.copy(); p[:6]=np.array([1.04115,.02243,.1185,3.05,.9685,.0555])+np.array([.12,-.016,-.08,-3.3,-.27,-1.33])*1.5*c2*(ton<1e-4); best=None
        for it in range(nit):
            b=camb(p,c2,e,ton); q=LK.parts(b,p[6]); X=sum(q.values()); u,F0,ld=fit(b,D,p)
            if best is None or X<best[0]: best=(X,p.copy(),{k:round(float(v),2) for k,v in q.items()},b['H0'],b['s8'],ld)
            p=p+u*SC
        b=camb(p,c2,e,ton); q=LK.parts(b,p[6]); X=sum(q.values())
        if X<best[0]: best=(X,p.copy(),{k:round(float(v),2) for k,v in q.items()},b['H0'],b['s8'],ld)
        print('ton %.0e c2 %.2e chi2 %.2f (linear model predicted %.2f) lndet %.2f H0 %.2f s8 %.4f tau %.4f %s'%(ton,c2,best[0],F0,best[5],best[3],best[4],best[1][5],best[2]),flush=True); return ton,c2,best[0],best[5],best[3],best[4],best[1].tolist()
    J=[(1e-2,1e-9)]+[(t,c) for t in tons for c in grid]; R_=pool.map(prof,J,chunksize=1); json.dump(R_,open(H+'/prof2_%s_r%g.json'%(sys.argv[1],rat),'w'))
