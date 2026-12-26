"""Likelihoods built from published data. Every class takes a core.Model and profiles its own nuisance parameters.
JUNO (207 d), Daya Bay (3158 d), KamLAND (4th result), IceCube-DeepCore (3 y, Analysis B), solar (Borexino points, SK+SNO fit)."""
import numpy as np, os, gzip, re
from core import *
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data'); CACHE=os.path.join(D,'cache'); os.makedirs(CACHE,exist_ok=True)
def cached(name,f):
    p=os.path.join(CACHE,name+'.npy')
    if not os.path.exists(p): np.save(p,f())
    return np.load(p)
def profile_linear(r0,A,Ci,prior):
    """min over a of (r0-A a)^T Ci (r0-A a) + sum (a/prior)^2 ; prior=inf -> free. returns a, chi2"""
    M=A.T@Ci@A+np.diag(np.where(np.isfinite(prior),1/np.where(np.isfinite(prior),prior,1)**2,0)); a=np.linalg.solve(M,A.T@Ci@r0)
    r=r0-A@a; return a,r@Ci@r+np.sum((a/prior)**2)

def light_heavy(w,q,L,E):
    """P_ee from eigenvalues w[e,k] and weights q[e,k]. With 6 states the 3 heavy ones interfere with the light ones only if the
    phase between them is small (<30 rad); otherwise that interference is averaged out, as it is in any real detector."""
    w=w[(...,)+(None,)*np.ndim(L)]; q=q[(...,)+(None,)*np.ndim(L)]; a=q*np.exp(-1j*w*L)
    if w.shape[1]==3: return np.abs(a.sum(1))**2
    l,h=a[:,:3].sum(1),a[:,3:].sum(1); coh=np.abs((w[:,3]-w[:,2])*L)<30
    return np.where(coh,np.abs(l+h)**2,np.abs(l)**2+np.abs(h)**2)

def reactor_eig(m,E,V):
    """(eigenvalues, |U_e k|^2, active norm) for antineutrinos: 3 light states if delta*E >> m', otherwise all 6 states exactly"""
    if m.kind=='as' and m.delta*E.min()<=1e4*np.sqrt(m.mp2.max()):
        w,Q=np.linalg.eigh(m.H6(E,V,-V/2,True)); return w,np.abs(Q[:,0,:])**2,1.
    w,Q=np.linalg.eigh(m.H3(E,V,True)); n=1.
    if m.kind=='as': n=1/(1+np.sum(np.abs(m.X(E,0.,True)[...,:,0])**2,axis=-1))**2
    return w,np.abs(Q[:,0,:])**2,n

class JUNO:
    """Same chi2 definition as the collaboration's released standalone fitter (arXiv:2609.37895 ancillary README), re-implemented here."""
    def __init__(s):
        P=D+'/juno/x/data_juno207day/'; rd=lambda f:np.genfromtxt(P+f,delimiter=',',comments='#')
        s.K=cached('juno_K',lambda:np.loadtxt(P+'combined_response_matrix.csv',delimiter=',').astype(np.float64))
        s.F=cached('juno_F',lambda:np.genfromtxt(P+'expected_nu_spectrum_per_core.csv',delimiter=',',comments='#',usecols=2).reshape(11,5600))
        s.E=(1.801+0.002*np.arange(5600)); s.L=np.array([52.77,52.64,52.74,52.82,52.41,52.49,52.11,52.19,215,411,261.429])
        t=np.genfromtxt(P+'prompt_energy_spectrum.csv',delimiter=',',comments='#'); hdr=[l for l in open(P+'prompt_energy_spectrum.csv') if l[0]=='#'][-1]
        cols=[c.strip().split()[0] for c in hdr[1:].split('|')]; g=lambda n:t[:,cols.index(n)]; s.t=t; s.cols=cols
        o=rd('other_background_spectra.csv'); s.Ec,s.w,s.N=t[:,0],t[:,1],t[:,2]
        post=np.array([0.0700,0.0235,0.1292,1.4142,0.0473,2.1235,0.9170,0.1076,0.5687]); pre=np.array([0.0700,0.0200,0.1000,1.0500,0.0466,1.2952,0.9177,0.0888,0.4200])
        s.sig=np.array([.04286,1.,1.,.25714,.5,np.inf,.1,.5,.738])
        B=np.array([o[:,6],o[:,3],o[:,4],g('Npred_9Li8He'),o[:,2],g('Npred_Geonu'),g('Npred_WorldRea'),o[:,5],g('Npred_Bipo')])
        s.B=B*(pre/post)[:,None]; sb=np.array([.0532,.6,.5,.2,.5,.05,.05,0,.05]); dd=np.array([1,1,1,1,0,0,0,0,1],bool)
        s.co=(sb**2)[:,None]*np.where(dd[:,None],.1/s.w,1.); s.co[7]=0
        s.C=rd('systematics_covariance_matrix.csv'); s.unosc=g('Npred_unosc'); s.pred=g('Npred_best_fit'); s.predsig=g('Npred_signal')
    def signal(s,m,rho=0.,n_only=False):
        w,q,nrm=reactor_eig(m,s.E*1e6,VCC_UNIT*2.45*.5*(1+rho)); arr=0
        for c in range(11):
            arr=arr+s.F[c]*light_heavy(w,q,s.L[c]*KM,s.E)*nrm
        return s.K@arr
    def chi2(s,m,ret=False,sig=None):
        S=s.signal(m) if sig is None else sig; a=np.zeros(10)
        A=np.vstack([s.B,S]).T; pr=np.append(s.sig,.014)
        def cinv(a):
            bk=s.B*(1+a[:9])[:,None]; ex=np.maximum(S*(1+a[9])+bk.sum(0),1e-12)
            return np.linalg.inv(s.C+np.diag(3/(1/np.maximum(s.N,1e-300)+2/ex)+(s.co*bk**2).sum(0)+1e-10))
        # C depends on a: iterate to a fixed point, then minimise the exact chi2 with a few Gauss-Newton steps
        r0=s.N-S-s.B.sum(0)
        for _ in range(4): a,_c=profile_linear(r0,A,cinv(a),pr)
        def f(a):
            r=r0-A@a; return r@cinv(a)@r+np.sum((a/pr)**2)
        c=f(a); H=np.linalg.inv(A.T@cinv(a)@A+np.diag(1/pr**2)); h=np.sqrt(np.diag(H))
        for _ in range(2):
            g=np.array([(f(a+d)-f(a-d))/2/np.abs(d).max() for d in np.diag(h*.1)]); an=a-H@g/2; cn=f(an)
            if cn<c: a,c=an,cn
            else: break
        return (c,a,S,(s.B*(1+a[:9])[:,None]).sum(0)) if ret else c

class DayaBay:
    """3 halls x 3 periods x 26 bins. The collaboration's Npred (their best fit) is corrected by the ratio of my smeared, core-summed P
    at the tested point to P at their best fit. Reactor flux is FREE in every energy bin, so only near/far information is used."""
    BL=np.array([[362.38,371.76,903.47,817.16,1353.62,1265.32],[357.94,368.41,903.35,816.90,1354.23,1265.89],[1332.48,1358.15,467.57,489.58,557.58,499.21],
        [1337.43,1362.88,472.97,495.35,558.71,501.07],[1919.63,1894.34,1533.18,1533.63,1551.38,1524.94],[1917.52,1891.98,1534.92,1535.03,1554.77,1528.05],
        [1925.26,1899.86,1538.93,1539.47,1556.34,1530.08],[1923.15,1897.51,1540.67,1540.87,1559.72,1533.18]])
    W=np.array([[2.082,2.874,2.516,2.554,2.825,1.976],[2.514,2.447,2.566,2.519,2.519,2.550]])
    ADS=[[[0,1],[2],[4,5,6]],[[0,1],[2,3],[4,5,6,7]],[[1],[2,3],[4,5,6,7]]]     # period -> hall -> detectors (7-AD period: AD1 removed)
    BF=dict(s13=(1-np.sqrt(1-.0851))/2,d31=2.466e-3+7.5e-5,d21=7.53e-5,s12=.307)      # abstract of 2211.14988: sin^2 2th13=0.0851, dm32=2.466e-3
    def __init__(s):
        O,P,Bk,Li=[],[],[],[]
        for h in (1,2,3):
            t=np.loadtxt(f'{D}/dayabay/IBDPromptSpectrum_EH{h}_3158days.txt'); b=np.loadtxt(f'{D}/dayabay/BackgroundSpectrum_EH{h}_3158days.txt').reshape(3,-1,9)
            O.append(t[:,3:6].T); P.append(t[:,6:9].T); Bk.append(b[:,:,3]); Li.append(b[:,:,7]); s.lo,s.hi=t[:,0],t[:,1]
        s.O,s.P,s.Bk,s.Li=[np.array(x).swapaxes(0,1) for x in (O,P,Bk,Li)]      # period,hall,bin
        s.Bshape=np.array([Bk[h] for h in range(3)]).swapaxes(0,1)
        e=np.arange(.7,12.6,.02)+.01; s.Ep=e; s.Enu=e+.784+.0*e; den=(s.P.sum((0,1))/(s.hi-s.lo)); shape=np.interp(e,(s.lo+s.hi)/2,den)
        sg=e*np.sqrt(.016**2+.081**2/e+.026**2/e**2)
        from math import erf
        ve=np.vectorize(erf); s.R=np.array([.5*(ve((h_-e)/sg/2**.5)-ve((l_-e)/sg/2**.5)) for l_,h_ in zip(s.lo,s.hi)])*shape*.02
        s.R0=s.R.sum(1); s.ref=s.Pbar(Model('3nu',**s.BF)); s.Leff=None
    def Pee_AD(s,m):
        w,q,nrm=reactor_eig(m,s.Enu*1e6,0.)
        return light_heavy(w,q,s.BL/1e3*KM,s.Enu)*np.reshape(nrm,(-1,1,1) if np.ndim(nrm) else ())
    def Pbar(s,m):
        P=s.Pee_AD(m); out=np.zeros((3,3,len(s.lo)))
        for p in range(3):
            wt=s.W[min(p,1)][None,:]/s.BL**2
            for h in range(3):
                a=s.ADS[p][h]; out[p,h]=s.R@((P[:,a]*wt[a]).sum((1,2))/wt[a].sum())/s.R0
        return out
    def chi2(s,m,ret=False):
        S=s.P*s.Pbar(m)/s.ref; n=S.shape[2]; y=(s.O-s.Bk-S).ravel(); var=np.maximum(s.O,1).ravel(); cols=[];pr=[]
        for i in range(n):                                             # free flux, bin by bin
            t=np.zeros_like(S); t[:,:,i]=S[:,:,i]; cols.append(t.ravel()); pr.append(np.inf)
        for h in range(3):
            t=np.zeros_like(S); t[:,h]=S[:,h]; nad=[2,2,4][h]; cols.append(t.ravel()); pr.append(.0013/np.sqrt(nad))      # uncorrelated efficiency
            ec=(s.lo+s.hi)/2; dS=np.gradient(S[:,h]/(s.hi-s.lo),ec,axis=1)*ec*(s.hi-s.lo)+S[:,h]
            t=np.zeros_like(S); t[:,h]=-dS; cols.append(t.ravel()); pr.append(.002/np.sqrt(nad))                            # uncorrelated energy scale
            t=np.zeros_like(S); t[:,h]=s.Li[:,h]; cols.append(t.ravel()); pr.append(.3)                                    # 9Li/8He rate
            t=np.zeros_like(S); t[:,h]=(s.Bk-s.Li)[:,h]; cols.append(t.ravel()); pr.append(.02)
        for p in range(3):
            t=np.zeros_like(S); t[p]=S[p]; cols.append(t.ravel()); pr.append(.01)                                          # flux change between periods
        A=np.array(cols).T; a,c=profile_linear(y,A,np.diag(1/var),np.array(pr)); return (c,a,S) if ret else c

class KamLAND:
    """85 bins of 0.1 MeV. Reactor sites: distances and powers of Table 2, hep-ph/0211266. The released best-fit oscillated column is
    multiplied by the ratio of my smeared P at the tested point to P at their KamLAND-only best fit (tan^2 th12=.436, sin^2 th13=.0315,
    dm21=7.48e-5, minimum of the released map). The nominal site powers do not describe the real running history (e.g. the Kashiwazaki shutdown
    after 2007), so the site weights are first calibrated on the RATIO OF THE TWO RELEASED PREDICTION COLUMNS. The data are not used for that."""
    L=np.array([160,180,191,213,139,88,145,344,344,295,414,561,755,430,784,824.]); W=np.array([24.6,13.7,10.2,10.6,4.5,1.6,4.9,14.2,13.2,3.3,3.8,6.0,6.7,4.1,3.3,5.3])
    BF=dict(s12=.436/1.436,s13=.0315,d21=7.48e-5)
    def __init__(s,extra=0.036):
        t=np.loadtxt(D+'/kamland/spectrum.dat'); s.e,s.N,s.no,s.osc=t[:,0],t[:,1],t[:,2],t[:,3]; s.bg=t[:,4:]    # acc, 9Li.., alpha-n etc, geo U, geo Th
        s.f=s.W/s.L**2; s.f=s.f/s.f.sum(); s.extra=extra      # 'extra' = far reactors (Korea and world), fully averaged
        s.et=np.arange(.6,9.2,.02); sg=.0655*np.sqrt(s.et); sh=np.interp(s.et,s.e,s.no)
        s.R=np.exp(-.5*((s.e[:,None]-s.et)/sg)**2)/sg*sh; s.R/=s.R.sum(1)[:,None]
        f0=s.f.copy(); mb=Model('3nu',**s.BF); k=(s.e<8)
        def res(x):
            s.f=f0*np.exp(x[:-1]); n=s.f.sum(); s.f=s.f/n; s.extra=extra*np.exp(x[-1]); return np.concatenate([(s.Pbar(mb)-s.osc/s.no)[k]/.01,x/.5])
        x,c,_=lm(res,np.zeros(len(f0)+1),np.full(len(f0)+1,.02),it=20); r=res(x); s.calib=(x,np.abs(r[:k.sum()]).max()*.01)
        s.ref=s.Pbar(mb)
    def Pbar(s,m):
        E=(s.et+.784)*1e6; w,q,nrm=reactor_eig(m,E,VCC_UNIT*2.7*.5)
        P=(light_heavy(w,q,s.L*KM,E)@s.f)*nrm
        return s.R@((1-s.extra)*P+s.extra*(q**2).sum(1)*nrm)
    def chi2(s,m,ret=False):
        R=s.osc*s.Pbar(m)/s.ref; B=s.bg; a=np.zeros(1+B.shape[1]); pr=np.array([.043,.03,.11,.3,np.inf,np.inf]) if B.shape[1]==5 else None
        dS=np.zeros_like(R)
        dS=-(np.gradient(R,s.e)*s.e+R); A=np.column_stack([R,B,dS]); pr=np.append(pr,.012); a=np.zeros(A.shape[1]); one=np.ones(A.shape[1]); one[-1]=0      # last: energy scale 1.2%
        for _ in range(8):                                            # Poisson likelihood, Newton iterations
            mu=np.maximum(A@(one+a),1e-6); g=A.T@(1-s.N/mu)+a/pr**2; H=(A.T*(s.N/mu**2+1e-9))@A+np.diag(1/pr**2); a=np.maximum(a-np.linalg.solve(H,g),-.999)
        mu=A@(one+a); c=2*np.sum(mu-s.N+np.where(s.N>0,s.N*np.log(np.maximum(s.N,1)/mu),0))+np.sum((a/pr)**2)
        return (c,a,R*(1+a[0]),(B*(1+a[1:-1])).sum(1),mu) if ret else c

class DeepCore:
    """IceCube-DeepCore 3 y, Analysis B: event-by-event MC, 128 bins, Honda flux, detector hyperplanes. Real atmospheric data 5.6-56 GeV."""
    def __init__(s):
        x=D+'/deepcore/x/analysis_b/'; mc=cached('dc_mcb',lambda:np.loadtxt(x+'neutrino_mc.csv',delimiter=',',skiprows=1))
        pdg,pid,rc,re_,cz,E,ty,w=mc.T; s.eb=np.geomspace(5.623413,56.23413,9); ec=np.array([6.6,8.7,11.7,15.6,20.7,27.7,36.9,49.1]); cb=np.linspace(-1,1,9); s.cb=cb
        ix=lambda p,c,e:(p.astype(int)*64+np.digitize(c,cb[1:-1])*8+np.abs(np.log(np.asarray(e)[:,None]/ec)).argmin(1))
        s.bin=ix(pid,rc,re_); rdc=lambda f:np.genfromtxt(x+f,delimiter=',',names=True,comments=None)
        def load(f):
            L=open(x+f).read().strip().split('\n'); n=[c.strip() for c in L[0].lstrip('# ').split(',')]; return dict(zip(n,np.array([list(map(float,l.split(','))) for l in L[1:]]).T))
        dt=load('data.csv'); s.N=np.zeros(128); s.N[ix(dt['pid'],dt['reco_coszen'],dt['reco_energy'])]=dt['count']
        mu=load('muons.csv'); s.mu=np.zeros(128); s.mue=np.zeros(128); j=ix(mu['pid'],mu['reco_coszen'],mu['reco_energy']); s.mu[j]=mu['count']; s.mue[j]=mu['abs_uncert']
        s.hp={}
        for k in ('all_nc','nue_cc','numu_cc','nutau_cc'):
            h=load(f'hyperplanes_{k}.csv'); j=ix(h['pid'],h['reco_coszen'],h['reco_energy']); M=np.zeros((128,6))
            for q,nm in enumerate(('offset','ice_absorption','ice_scattering','opt_eff_overall','opt_eff_lateral','opt_eff_headon')): M[j,q]=h[nm]
            s.hp[k]=M
        # flux (solar min/max average), per GeV m2 s sr
        fl=[]
        for y in ('min','max'):
            rows=[list(map(float,l.split())) for l in gzip.open(f'{D}/deepcore/spl-ally-20-01-sol{y}.d.gz','rt') if re.match(r'\s*\d\.\d+E',l)]; fl.append(np.array(rows).reshape(20,101,5))
        f=(fl[0]+fl[1])/2; lE=np.log(f[0,:,0]); czc=np.linspace(.95,-.95,20)[::-1]; F=np.log(f[::-1,:,1:])         # ascending cosz
        def bil(T,xg,yg,x_,y_):
            i=np.clip(np.searchsorted(xg,x_)-1,0,len(xg)-2); j=np.clip(np.searchsorted(yg,y_)-1,0,len(yg)-2); u=np.clip((x_-xg[i])/(xg[i+1]-xg[i]),0,1); v=np.clip((y_-yg[j])/(yg[j+1]-yg[j]),0,1)
            return T[i,j]*(1-u)*(1-v)+T[i+1,j]*u*(1-v)+T[i,j+1]*(1-u)*v+T[i+1,j+1]*u*v
        anti=pdg<0; T=1022*86400.; fm=np.exp(bil(np.where(anti[:,None],1,1)*0+0,czc,lE,cz,np.log(E))) if False else None
        gm=[np.exp(bil(F[...,k],czc,lE,cz,np.log(E))) for k in range(4)]   # numu numubar nue nuebar
        s.fmu=np.where(anti,gm[1],gm[0])*w*T; s.fe=np.where(anti,gm[3],gm[2])*w*T
        s.anti=anti; s.E=E; s.cz=cz; s.nc=ty==0; s.fl=np.abs(pdg).astype(int); s.cls=np.where(s.nc,0,np.select([s.fl==12,s.fl==14],[1,2],3)); s.lE=np.log(E/20.)
        s.gE=np.geomspace(1,1000,181); s.gc=np.concatenate([np.linspace(-1,0,61),np.linspace(.1,1,8)])
        xg=np.log(s.gE); yg=s.gc; X=np.clip(np.log(E),xg[0],xg[-1]); i=np.clip(np.searchsorted(xg,X)-1,0,len(xg)-2); j=np.clip(np.searchsorted(yg,cz)-1,0,len(yg)-2)
        s.ij=(i,j,(X-xg[i])/(xg[i+1]-xg[i]),(cz-yg[j])/(yg[j+1]-yg[j]))
        s.fin=np.select([s.fl==12,s.fl==14],[0,1],2)
        s.EE,s.CC=[q.ravel() for q in np.meshgrid(s.gE*1e9,s.gc,indexing='ij')]; s.lay=earth_layers(s.CC)
        s.a0=None
        # the binned expectation is linear in P on the (E,cos z) grid: precompute T[anti][final flavour][parent][kind] : 128 bins x grid nodes
        nn=len(s.gE)*len(s.gc); nc_=len(s.gc); s.T={}; I,J,U_,V_=s.ij; W3=(np.ones(len(E)),s.lE,s.lE**2/2); s.NC={}
        for an in (0,1):
            for f in (0,1,2):
                k=(anti==bool(an))&(s.fin==f)&~s.nc
                for p,wf in ((0,s.fe),(1,s.fmu)):
                    for q in range(3):
                        T=0
                        for di,wi in ((0,1-U_[k]),(1,U_[k])):
                            for dj,wj in ((0,1-V_[k]),(1,V_[k])):
                                T=T+np.bincount(s.bin[k]*nn+(I[k]+di)*nc_+J[k]+dj,wf[k]*W3[q][k]*wi*wj,minlength=128*nn)
                        s.T[an,f,p,q]=T.reshape(128,nn)
            for p,wf,fl_ in ((0,s.fe,12),(1,s.fmu,14)):               # NC events: the flavour sum is not changed by oscillations; S admixture < 1e-10
                k=(anti==bool(an))&s.nc&(s.fl==fl_)
                for q in range(3): s.NC[an,p,q]=np.bincount(s.bin[k],wf[k]*W3[q][k],minlength=128)
        s.var=np.bincount(s.bin,(.5*s.fmu*((s.fl==14)|(s.fl==16)))**2+(s.fe*(s.fl==12))**2,minlength=128)      # MC statistical variance (approximate, small)
    def base(s,m):
        """split histograms [nu/nubar][class nc,nue,numu,nutau][128] by parent (m: numu, e: nue) and power of ln E, for oscillation model m"""
        o={k:np.zeros((2,4,128)) for k in ('m','e','mE','eE','mE2','eE2')}
        for an in (0,1):
            P=np.abs(evolve_layers(m,s.EE,s.lay,bool(an)))**2
            for p,pn in ((0,'e'),(1,'m')):
                for q,qn in enumerate(('','E','E2')):
                    o[pn+qn][an,0]=s.NC[an,p,q]
                    for f in (0,1,2): o[pn+qn][an,1+f]=s.T[an,f,p,q]@P[:,f,p]
        o['var']=s.var; return o
    # nuisances: ln norm, dgamma, nue/numu, nu/nubar, NC norm, nutau unused, ice_abs, ice_scat, opt_overall, opt_lateral, opt_headon, muon norm
    X0=np.array([0,0,0,0,0,0,0,1.,0,-1.,1.]); SD=np.array([np.inf,.10,.05,.10,.20,.1,.1,.1,1.,np.inf,np.inf]); ST=np.array([.02,.02,.02,.05,.05,.02,.02,.02,.2,.3,.2])
    def expect(s,b,a):
        dg=a[1]; g=lambda k:b[k]+dg*b[k+'E']+dg**2*b[k+'E2']; H=g('m')+(1+a[2])*g('e'); H=H[0]*(1+a[3])+H[1]*(1-a[3]); H=H*np.exp(a[0]); H[0]*=1+a[4]
        v=np.array([1,100*a[5],100*a[6],a[7],a[8]*10+25,a[9]]); f=np.array([s.hp[k]@v for k in ('all_nc','nue_cc','numu_cc','nutau_cc')])
        return (H*f).sum(0)+a[10]*s.mu
    def chi2(s,m,ret=False,x0=None):
        b=s.base(m); X0=s.X0 if x0 is None else x0; cen=np.array([0,0,0,0,0,0,0,1.,0,0,0])
        def res(a):
            mu=np.maximum(s.expect(b,a),1e-3); var=mu+a[10]**2*s.mue**2+b['var']; return np.concatenate([(s.N-mu)/np.sqrt(var),np.where(np.isfinite(s.SD),(a-cen)/s.SD,0)])
        a,c,cov=lm(res,X0 if s.a0 is None else s.a0,s.ST,it=25,tol=1e-4); s.a0=a
        return (c,a,s.expect(b,a),b) if ret else c

class Solar:
    """P_ee(E): exact light-block eigenstates in the BS2005(AGS,OP) Sun, production-weighted, adiabatic, phase averaged. Day (no Earth effect)."""
    COL=dict(pp=5,b8=6,be7=10,pep=11); Eav=dict(pp=.267,be7=.862,pep=1.44)
    def __init__(s):
        t=np.array([list(map(float,l.split())) for l in open(D+'/solar/bs2005agsopflux.dat') if re.match(r'\s*0\.\d+\s+\d+\.\d+\s',l) and len(l.split())==13])
        s.r=t[:,0]; s.ne=10**t[:,2]; s.f={k:t[:,c]/t[:,c].sum() for k,c in s.COL.items()}
        st=np.array([list(map(float,l.split())) for l in open(D+'/solar/bs05_agsop.dat') if re.match(r'\s*\d\.\d{7}\s',l)]); X=np.interp(s.r,st[:,1],st[:,6]); s.nn=s.ne*(1-X)/(1+X)
        s.g=np.linspace(0,s.ne.max()*1.0001,160)      # P_ee tabulated against n_e at production
        s.bx=[('pp',.267,.57,.09),('be7',.862,.53,.05),('pep',1.44,.43,.11)]     # Borexino, Nature 562 (2018) 505, text next to Fig. 3 (HZ-SSM)
        c=np.array([.308,-.0044,.0016]); e=np.array([.015,.0034,.0017]); R=np.array([[1,-.474,-.394],[-.474,1,.391],[-.394,.391,1]])     # SK+SNO quadratic fit, Table VIII of 2312.12907
        s.c0=c; s.Ci=np.linalg.inv(np.outer(e,e)*R); s.cov=np.outer(e,e)*R
    def pee(s,m,E,src='b8'):
        """E in MeV (array)"""
        out=[]
        for e in np.atleast_1d(E):
            V=VCC_UNIT*s.g; small=m.kind=='as' and m.delta*e*1e6<=1e4*np.sqrt(m.mp2.max())
            if small:
                nn=np.interp(s.g,s.ne[::-1],s.nn[::-1]); H=np.array([m.H6([e*1e6],v,-VCC_UNIT*q/2)[0] for v,q in zip(V,nn)]); w,Q=np.linalg.eigh(H); w0,Q0=np.linalg.eigh(m.H6([e*1e6],0,0)[0])
                P=(np.abs(Q[:,0,:])**2)@(np.abs(Q0[0,:])**2)
            else:
                H=np.concatenate([m.H3([e*1e6],v) for v in V]); w,Q=np.linalg.eigh(H); w0,Q0=np.linalg.eigh(m.H3([e*1e6],0.)[0]); nrm=1.
                if m.kind=='as': X=m.X([e*1e6]); nrm=1/(1+np.sum(np.abs(X[0,:,0])**2))**2
                P=(np.abs(Q[:,0,:])**2)@(np.abs(Q0[0,:])**2)*nrm
            out.append(np.sum(s.f[src]*np.interp(s.ne,s.g,P)))
        return np.array(out)
    def quad(s,m,E=np.linspace(4,14,11)):
        p=s.pee(m,E,'b8'); w=np.exp(-.5*((E-9)/2.5)**2); return np.polyfit(E-10,p,2,w=w)[::-1]
    def chi2(s,m,ret=False):
        p=np.array([s.pee(m,e,k)[0] for k,e,_,_ in s.bx]); c=np.sum(((p-[b[2] for b in s.bx])/[b[3] for b in s.bx])**2); q=s.quad(m); d=q-s.c0; c2=d@s.Ci@d
        return (c+c2,p,q,c,c2) if ret else c+c2
