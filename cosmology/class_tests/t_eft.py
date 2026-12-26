"""c2 with standard massless neutrinos: response R=X(c2)/X(GR)-1 in CLASS (c14->0) against EFTCAMB Horava (finite c14), same fixed h and YHe.
eft_on/: EFTCAMB spectra with the perturbations modified from scale factor 'on' (setup/eftcamb_out used the EFTCAMB default 1e-2)"""
from cmpl import *; import glob,json,re
p={**COS,**CL,**FIT,'N_ur':3.044,'YHe':.2454,'P_k_max_1/Mpc':1.}; p.pop('non_linear'); p.pop('hmcode_version')
C=[0,1e-3,2.4e-3,1e-2]; R=run([(AE,{**p,**({'ae_c2':c} if c else {})}) for c in C],14,4)
print('sigma8 CLASS',{c:round(r['s8'],5) for c,r in zip(C,R)})
E0=np.load(F+'/setup/eftcamb_out/lcdm_eftflag0.npz'); bands=((2,10),(11,30),(31,200),(201,800),(801,2000)); l=np.arange(2001)
e=lambda z: dict(tt=z['unlensed'][:,0],ee=z['unlensed'][:,1],te=z['unlensed'][:,3],pp=z['lens_potential'][:,0])
print('each entry: max|response| in EFTCAMB -> max|response(CLASS)-response(EFTCAMB)|, in l bands',bands,'; unlensed; TE relative to sqrt(TT EE)')
fs=[(2.4e-3,'setup, on=1e-2',F+'/setup/eftcamb_out/horava_c2_2.4e-03_c14_1e-04.npz')]
for f in glob.glob(H+'/eft_on/*.npz'): j=json.loads(str(np.load(f)['meta'])); fs.append((j['eft']['Horava_lambda'],'on=%s c14=%g'%(f.split('_on_')[1][:-4],j['eft']['Horava_eta']),f))
b=e(E0)
for c,n,f in sorted(fs,key=lambda x:(x[0],-float(re.search('on=([0-9e.-]+)',x[1])[1]))):
    i=C.index(c); z=np.load(f); a=e(z); print('c2=%g  %s  sigma8 %.5f'%(c,n,json.loads(str(z['meta']))['sigma8'][-1]))
    for q in ('tt','ee','te','pp'):
        L=slice(0,2001); nc=R[0]['u_'+q][L] if q!='te' else np.sqrt(R[0]['u_tt'][L]*R[0]['u_ee'][L]); ne=b[q][L] if q!='te' else np.sqrt(b['tt'][L]*b['ee'][L])
        with np.errstate(all='ignore'): rc=(R[i]['u_'+q][L]-R[0]['u_'+q][L])/nc; re_=(a[q][L]-b[q][L])/ne
        print('   %s '%q+'  '.join('%.1e->%.1e'%(abs(re_[(l>=x)&(l<=y)]).max(),abs(rc-re_)[(l>=x)&(l<=y)].max()) for x,y in bands))
    kh=z['k_h']*.6736; rk=z['pk'][0]/E0['pk'][0]-1; rcl=np.interp(np.log(kh),np.log(R[i]['kk']),R[i]['plin0']/R[0]['plin0']-1); m=[(kh>x)&(kh<y) for x,y in ((1e-4,1e-3),(1e-3,1e-2),(1e-2,.1),(.1,.9))]
    print('   P(k,z=0) k=1e-4..1e-3..1e-2..0.1..0.9/Mpc: '+'  '.join('%.1e->%.1e'%(abs(rk[u]).max(),abs(rk-rcl)[u].max()) for u in m))
    print('   H(z) CLASS/EFTCAMB-1:',' '.join('%.0e'%(np.interp(np.log(1+Z),np.log(1+R[i]['bg_z'][::-1]),R[i]['bg_H [1|Mpc]'][::-1])*299792.458/h-1) for Z,h in zip(z['z_bg'],z['H_z'])))
