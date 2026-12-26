"""class_aether vs independent_solver (nboltz) vs EFTCAMB: responses X(model)/X(GR)-1, compared as |difference| / max|effect| in bands"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import pickle,numpy as np; F=CROOT; R=pickle.load(open('class_runs.pkl','rb')); O=F+'/independent_solver/out/'
from scipy.interpolate import CubicSpline as CS
G=np.load(O+'cl_GR.npz'); T0=np.load(O+'model_GR.npz'); l=G['l'].astype(int); lz=lambda z:-np.log1p(z)
bands=((2,9),(10,29),(30,199),(200,799),(800,2500)); rows=[]
def band(e,d): return '  '.join('%5.2f/%.3f'%(100*abs(e[m]).max(),100*abs(d[m]).max()) for m in [(l>=a)&(l<=b) for a,b in bands])
print('A. unlensed C_l responses. each entry: max |effect| % / max |CLASS - nboltz| % (percentage points), l bands',bands,'; TE normalised to sqrt(TT EE); pp: line of sight l<60, Limber above')
tot={}
for n in R:
    if n=='GR': continue
    c=np.load(O+f'cl_{n}.npz'); print(n)
    for q in ('tt','ee','te','pp'):
        a,b=R[n]['u_'+q][l],R['GR']['u_'+q][l]; N=np.sqrt(R['GR']['u_tt'][l]*R['GR']['u_ee'][l]) if q=='te' else b
        rc=(a-b)/N
        if q=='pp': rn=np.where(l<60,c['pp']/G['pp'],c['pp_limber']/G['pp_limber'])-1
        else: rn=(c[q]-G[q])/(np.sqrt(G['tt']*G['ee']) if q=='te' else G[q])
        d=rc-rn; print('  '+q,band(rn,d)); tot[n,q]=(abs(rn).max(),abs(d).max(),np.sqrt((d**2).mean()/(rn**2).mean()))
    # P_cb
    t=np.load(O+f'model_{n}.npz'); s='  Pcb '
    for z in (0,1,10,100):
        i=list(t['zP']).index(z); m=(t['kP']>1.2e-4)&(t['kP']<.98); rn=(t['P_cb'][i]/T0['P_cb'][i]-1)[m]; rc=np.interp(np.log(t['kP'][m]),np.log(R[n]['kk']),R[n]['plin%g'%z]/R['GR']['plin%g'%z]-1); s+=' z=%g %.2f/%.3f'%(z,100*abs(rn).max(),100*abs(rc-rn).max()); 
        if z==0: tot[n,'P']=(abs(rn).max(),abs(rc-rn).max(),np.sqrt(((rc-rn)**2).mean()/(rn**2).mean()))
    f=lambda r:CS(lz(r['bg_z'])[r['bg_z']<1e6],np.log(r['bg_H [1|Mpc]'])[r['bg_z']<1e6]); zz=t['bg_z'][(t['bg_z']<1e5)]; x=lz(zz)
    dn=np.interp(x,lz(t['bg_z']),np.log(t['bg_H'])-np.log(T0['bg_H'])); dc=f(R[n])(x)-f(R['GR'])(x)
    print(s+'  H %.3f/%.4f'%(100*abs(dn).max(),100*abs(dn-dc).max()))
print('\nsummary: rms(difference)/rms(effect) %'); print('%-16s'%'','  '.join('%6s'%q for q in ('tt','ee','te','pp','P')))
for n in R:
    if n!='GR': print('%-16s'%n,'  '.join('%6.2f'%(100*tot[n,q][2]) for q in ('tt','ee','te','pp','P')))
print('\nB. transfers (absolute, CLASS fit precision, Newtonian-gauge values): max over k,z of |difference|/max_z|f| per k; and for the response of phi+psi: effect % / difference pp')
KT=T0['k']; ZT=T0['z']; ZU=[1100,264,100,30,10,3,1,.3,0]; jz=[list(ZT).index(z) for z in ZU]
for n in R:
    t=np.load(O+f'model_{n}.npz'); o=[]; e=[]
    for i,k in enumerate(KT):
        g=lambda r,q:np.interp([lz(z) for z in ZU],np.log(r[f'p{i}_a']),r[f'p{i}_{q}']); sc=lambda q:abs(t['tr_'+q][i]).max()
        o.append([abs(g(R[n],a)-t['tr_'+b][i,jz]).max()/abs(t['tr_'+b][i,jz]).max() for a,b in (('phi','phi'),('psi','psi'),('theta_b','tb'))+((('theta_ae','thu'),) if n!='GR' else ())])
        w=lambda m:m['tr_phi'][i,jz]+m['tr_psi'][i,jz]; wc=lambda r:g(r,'phi')+g(r,'psi'); en=w(t)/w(T0)-1; ec=wc(R[n])/wc(R['GR'])-1; e.append((abs(en).max(),abs(en-ec).max()))
    o=np.array(o); e=np.array(e); print('%-16s'%n,'phi %.0e psi %.0e theta_b %.0e'%tuple(o[:,:3].max(0)),'theta_u %.0e'%o[:,3].max() if n!='GR' else '', '' if n=='GR' else ' phi+psi response by k: '+' '.join('%.2f/%.3f'%(100*a,100*b) for a,b in e))
print('\nC. EFTCAMB Horava c14=1e-5, turn-on a=1e-8, standard massless neutrinos: effect %/|CLASS-EFTCAMB| pp'); E=O+'eftcamb/'; e0=np.load(E+'c2_0_c14_0_ton_0_acc1.npz'); l0=l; l=np.arange(2,2501)
import subprocess,sys; sys.path.insert(0,F+'/class_tests')
from cmpl import *
p={**COS,**FIT,'YHe':.2454,'output':'tCl,pCl,lCl,mPk','l_max_scalars':2600,'P_k_max_1/Mpc':1.2,'lensing':'yes','N_ur':3.044}
rr=run([(AE,p)]+[(AE,{**p,'ae_c2':c}) for c in (1e-3,2.4e-3,1e-2)],24,4)
for c,r in zip(('0.001','0.0024','0.01'),rr[1:]):
    z=np.load(E+f'c2_{c}_c14_1e-05_ton_1e-08_acc1.npz'); print('c2='+c)
    for s,key in (('u','unlensed'),('l','lensed')):
        for q,j in (('tt',0),('ee',1),('te',3)):
            a,b=r[s+'_'+q][l],rr[0][s+'_'+q][l]; A,Bb=z[key][l,j],e0[key][l,j]; N=b if q!='te' else np.sqrt(rr[0][s+'_tt'][l]*rr[0][s+'_ee'][l]); Ne=Bb if q!='te' else np.sqrt(e0[key][l,0]*e0[key][l,1]); re_=(A-Bb)/Ne; print('  %s %s '%(key,q),band(re_,(a-b)/N-re_))
    re_=z['lens_potential'][l,0]/e0['lens_potential'][l,0]-1; print('  pp',band(re_,r['u_pp'][l]/rr[0]['u_pp'][l]-1-re_))
    kh=z['k_h']*.6736; m=(kh>2e-4)&(kh<.98); re_=(z['pk'][0]/e0['pk'][0]-1)[m]; rc=np.interp(np.log(kh[m]),np.log(r['kk']),r['plin0']/rr[0]['plin0']-1); print('  P(k,0) %.2f/%.3f'%(100*abs(re_).max(),100*abs(re_-rc).max()))
