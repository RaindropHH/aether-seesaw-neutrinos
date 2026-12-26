"""Linear growth numbers at the CMB+DESI best fits (validation/fitpts.json, fitpts_x.json): sigma8, S8, f sigma8(z), Weyl amplitude; chi2 against weak lensing S8 and RSD.
sigma8 from P(k) (GR points: also total matter with 0.06 eV); f sigma8 = d sigma8_cb/dln a from P_cb(k,z), z step .01. Omega_m: relics are not matter in the aether models; GR .06 eV uses cb+nu for sigma8/S8 as the surveys do."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json; F=CROOT; V=F+'/validation'; sys.path[:0]=[V,F+'/setup',*__import__('glob').glob(F+'/class_aether/build/lib.*')]
import numpy as np, aefit, classy
D=F+'/packages/data/bao_data/'
Q=json.load(open(V+'/fitpts.json')); X=json.load(open(V+'/fitpts_x.json')); print(list(Q),list(X))
PTS={'LCDM .06 eV':Q['GR 0.06'],'massless':Q['GR massless'],**{'massless+c2':Q[k] for k in Q if k.startswith('c2') or 'c2 only' in k},'B x=1e-4':X['0.0001'],'B x=.25':X['0.25'],'B x=1':X['1.0']}
kk=np.geomspace(1e-4,4.5,900); lk=np.log(kk)
def sig(P,R): x=kk*R; W=3*(np.sin(x)-x*np.cos(x))/x**3; return np.sqrt(np.trapezoid(P*kk**3*W**2,lk)/2/np.pi**2)
ZE=[.15,.295,.30,.38,.51,.698,.706,.85,.919,1.317,1.48,1.491]; RES={}
for n,r in PTS.items():
    p=aefit.convert({**r['fixed'],**r['params']}); p.update({'output':'mPk,mTk,vTk','P_k_max_1/Mpc':5.,'z_max_pk':2.}); [p.pop(k,None) for k in ('non_linear','hmcode_version','lensing','l_max_scalars')]
    c=classy.Class(); c.set(p); c.compute(); h=c.h(); w=float(p['omega_b'])+float(p['omega_cdm']); nu=n.startswith('LCDM')
    pcb=(lambda k,z:c.pk_cb_lin(k,z)) if nu else (lambda k,z:c.pk_lin(k,z)); S=lambda z,R,f:sig(np.array([f(k,z) for k in kk]),R)
    s8cb=S(0,8/h,pcb); s8m=S(0,8/h,lambda k,z:c.pk_lin(k,z)); Om=c.Omega_m() if nu else w/h**2; d=.01
    fs=lambda z,R:-(1+z)*(S(z+d,R,pcb)-S(max(z-d,0),R,pcb))/(z+d-max(z-d,0))
    rd=c.rs_drag(); Rs=8/.6736*rd/147.09    # DESI ShapeFit smoothing radius: 8 fid. Mpc/h scaled with the sound horizon (2411.12021 sec 4.2.3)
    o=dict(c2=float(p.get('ae_c2',0)),h=h,Om=Om,Om_class=c.Omega_m(),s8_m=s8m,s8_cb=s8cb,S8=s8m*np.sqrt(Om/.3),rd=rd,fs8={z:fs(z,8/h) for z in ZE},fss8={z:fs(z,Rs) for z in ZE},DM={z:c.angular_distance(z)*(1+z)/rd for z in ZE},DH={z:1/c.Hubble(z)/rd for z in ZE})
    o['fs8_0.5']=o['fs8'][.51]; T={}
    for z in (0.,.3,.5,1.):
        t=c.get_transfer(z); k=t['k (h/Mpc)']*h; dcb=(float(p['omega_b'])*t['d_b']+float(p['omega_cdm'])*t['d_cdm'])/w; T[z]={kv:float(np.interp(np.log(kv),np.log(k),k*k*(t['phi']+t['psi'])/2*2/(3*w/2997.92458**2*(1+z))/dcb)) for kv in (.02,.1,.3)}
    o['weyl_over_newton']=T; RES[n]=o; print(n,{a:(round(b,5) if isinstance(b,float) else b) for a,b in o.items() if a in('c2','h','Om','s8_m','s8_cb','S8','rd','fs8_0.5')},'Weyl/(1.5 w_cb delta_cb a^-1):',{z:{k:round(v,4) for k,v in q.items()} for z,q in T.items()},flush=True)
    c.struct_cleanup(); c.empty()
json.dump(RES,open('out/c1_growth.json','w'),indent=1)
