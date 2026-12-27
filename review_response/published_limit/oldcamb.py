"""runs the public EFTCAMB of March 2019 (commit c08ea08 = the EFTCAMB submodule of public EFTCosmoMC, 15.3.2019 to 20.8.2020 and still today).
run(dict of ini overrides) -> dict tt,te,ee,bb (muK^2, l(l+1)/2pi), pp ([l(l+1)]^2/2pi), s8, thstar, H0"""
import shutil,os,subprocess,tempfile,time,re,sys
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); SRC=H+'/public_code/src_c08ea08'
def ini(H0=70.,ombh2=.0226,omch2=.112,As=2.1e-9,ns=.96,tau=.09,eta=0.,lam=0.,xi=0.,ton=1e-2,mnu=0.,lmax=2700,acc=1.,lacc=1.,eft=True,kmax=30000,phys=False,math=False,prior=True,nl=0,r=0.,neff=3.046,YHe=.2453,transfer=True,feedback=0,extra='',PKZ='',kpk=2,npk=1):
    om=mnu/94.07*(3.046/3)**.75 if mnu>0 else 0.   # as CosmoMC
    return f"""output_root=OUT
get_scalar_cls=T
get_vector_cls=F
get_tensor_cls={'T' if r>0 else 'F'}
get_transfer={'T' if transfer else 'F'}
do_lensing=T
do_nonlinear={nl}
l_max_scalar={lmax}
k_eta_max_scalar={kmax}
l_max_tensor=1500
k_eta_max_tensor=3000
EFTflag={4 if eft else 0}
FullMappingEFTmodel=1
HoravaSolarSystem=F
Horava_xi={xi}
Horava_lambda={float(lam)!r}
Horava_eta={float(eta)!r}
EFT_mathematical_stability={'T' if math else 'F'}
EFT_physical_stability={'T' if phys else 'F'}
EFT_additional_priors={'T' if prior else 'F'}
EFTCAMB_turn_on_time={ton}
feedback_level={feedback}
use_physical=T
ombh2={ombh2}
omch2={omch2}
omnuh2={om}
omk=0
hubble={H0}
w=-1
cs2_lam=1
temp_cmb=2.7255
helium_fraction={YHe}
massless_neutrinos={neff if mnu==0 else neff-3.*1.0}
nu_mass_eigenstates={0 if mnu==0 else 1}
massive_neutrinos={0 if mnu==0 else 3}
share_delta_neff=T
nu_mass_fractions=1
initial_power_num=1
pivot_scalar=0.05
pivot_tensor=0.05
scalar_amp(1)={As}
scalar_spectral_index(1)={ns}
scalar_nrun(1)=0
scalar_nrunrun(1)=0
tensor_spectral_index(1)=0
tensor_nrun(1)=0
tensor_parameterization=1
initial_ratio(1)={r}
reionization=T
re_use_optical_depth=T
re_optical_depth={tau}
re_delta_redshift=0.5
re_ionization_frac=-1
RECFAST_fudge=1.14
RECFAST_fudge_He=0.86
RECFAST_Heswitch=6
RECFAST_Hswitch=T
initial_condition=1
COBE_normalize=F
CMB_outputscale=7.42835025e12
transfer_high_precision=T
transfer_kmax={kpk}
transfer_k_per_logint=0
transfer_num_redshifts={npk}
transfer_interp_matterpower=T
transfer_power_var=7
{PKZ or chr(10).join(['transfer_redshift(1)=0','transfer_filename(1)=tr.dat','transfer_matterpower(1)=mp.dat'])}
scalar_output_file=scal.dat
lensed_output_file=lens.dat
total_output_file=
lens_potential_output_file=lpot.dat
tensor_output_file=tens.dat
lensed_total_output_file=ltot.dat
FITS_filename=
do_lensing_bispectrum=F
do_primordial_bispectrum=F
bispectrum_nfields=1
bispectrum_slice_base_L=0
bispectrum_ndelta=1
bispectrum_delta(1)=0
bispectrum_do_fisher=F
bispectrum_fisher_noise=0
bispectrum_fisher_noise_pol=0
bispectrum_fisher_fwhm_arcmin=7
bispectrum_full_output_file=
bispectrum_full_output_sparse=F
bispectrum_export_alpha_beta=F
lensing_method=1
accurate_BB=F
massive_nu_approx=1
accurate_polarization=T
accurate_reionization=T
do_tensor_neutrinos=T
do_late_rad_truncation=T
halofit_version=5
number_of_threads=0
high_accuracy_default=T
accuracy_boost={acc}
l_accuracy_boost={lacc}
l_sample_boost=1
{extra}
"""
def run(th=4,src=SRC,timeout=600,keep=False,**k):
    s=ini(**k); td=tempfile.mkdtemp(dir=tempfile.gettempdir()); t=time.time()
    open(td+'/p.ini','w').write(s.replace('OUT',td+'/o'))
    e=dict(os.environ,OMP_NUM_THREADS=str(th),OMP_STACKSIZE='64M')
    try: p=subprocess.run([src+'/camb',td+'/p.ini'],capture_output=True,text=True,env=e,timeout=timeout,cwd=src)
    except subprocess.TimeoutExpired:
        shutil.rmtree(td); return dict(err='timeout',t=time.time()-t)
    o=dict(t=time.time()-t,out=p.stdout[-3000:]+p.stderr[-1500:])
    try:
        L=np.loadtxt(td+'/o_lens.dat'); P=np.loadtxt(td+'/o_lpot.dat'); n=int(L[-1,0])+1
        for i,c in enumerate(('tt','ee','bb','te')): o[c]=np.zeros(n); o[c][2:]=L[:,1+i]
        o['pp']=np.zeros(int(P[-1,0])+1); o['pp'][2:]=P[:,5]; S=np.loadtxt(td+'/o_scal.dat'); o['utt']=np.r_[0,0,S[:,1]]; o['uee']=np.r_[0,0,S[:,2]]
        if k.get('r',0)>0: T=np.loadtxt(td+'/o_tens.dat'); o['tbb']=np.r_[0,0,T[:,3]]
        m=re.findall(r'sigma8 \(all matter\) =\s*([\d.Ee+-]+)',p.stdout); o['s8']=float(m[-1]) if m else np.nan
        for a,b in (('thstar','100\\*theta'),('zstar','zstar'),('age','Age of universe/GYr'),('rdrag','r_s\\(zdrag\\)/Mpc')):
            m=re.search(b+r'\s*=\s*([\d.]+)',p.stdout); o[a]=float(m.group(1)) if m else np.nan
    except Exception as x: o['err']=repr(x)
    if not keep: shutil.rmtree(td)
    else: o['dir']=td
    return o
