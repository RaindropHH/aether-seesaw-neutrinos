"""Best-fit spectra and data residuals (CMB+DESI). Data points: generalised-least-squares amplitudes of offsets D_l = D_l(reference)+a_b in l bins,
from the full CamSpec covariance with the reference model's nuisance parameters. Writes residuals.npz"""
import os; os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
from run import *; from fitlib import *; from proflib import theory
M={'LCDM .06 eV':'CMB+desi|hm15|m06|','GR massless':'CMB+desi|hm15|massless|','massless + c2 (best)':'CMB+desi|hm15|c2|free','B, x=1e-4':'CMB+desi|hm15|B|x=0.0001','B, x=1':'CMB+desi|hm15|B|x=1'}
if __name__=='__main__':
    install(); R0=load_all(); L=Likes(COMBO['CMB']+['desi']); pl=pool(2,1)
    T=dict(zip(M,pl.starmap(theory,[({**R0[n]['fixed'],**R0[n]['params']},AE) for n in M.values()],chunksize=1))); pl.close()
    out={'models':np.array(list(M))}; ref='LCDM .06 eV'; q=R0[M[ref]]['nuis']; fc=L.fc; cs=fc.L
    for m,t in T.items():
        for k in ('tt','te','ee','pp'): out[m+'/'+k]=t[k]
    # CamSpec: residual = data/1 - fg/cal - T/cal
    a=fc.coef_fix(q); ct=fc.coef_T(q); V=fc.blocks(T[ref]); r=fc.fix@a+V@ct
    ed={'tt':np.r_[30:250:44,250:2501:75],'te':np.r_[30:2001:90],'ee':np.r_[30:2001:90]}; A=[];lab=[]
    for j,(i,k) in enumerate(((1,'tt'),(2,'tt'),(3,'tt'),(4,'te'),(5,'ee'))):
        l=np.asarray(cs.ell_ranges[i])
        for b in range(len(ed[k])-1):
            s=(l>=ed[k][b])&(l<ed[k][b+1])
            if s.any():
                if (k,b) not in lab: lab.append((k,b)); A.append(np.zeros(fc.N))
                A[lab.index((k,b))][fc.off[i]:fc.off[i+1]][s]=-ct[j]
    A=np.array(A).T; Ci=cs.covinv; Fm=A.T@(Ci@A); C=np.linalg.inv(Fm); x=C@(A.T@(Ci@r)); print('CamSpec chi2 at reference',r@Ci@r)
    for k in ed:
        i=[n for n,(kk,b) in enumerate(lab) if kk==k]; b=[lab[n][1] for n in i]; out['d_'+k]=np.array([[(ed[k][c]+ed[k][c+1]-1)/2 for c in b],x[i],np.sqrt(np.diag(C)[i])])
    fl=L.fl; out['lens_d']=fl.d; out['lens_err']=np.sqrt(np.diag(np.linalg.inv(fl.C)))
    d=fl.lik.data; print({k:np.shape(v) for k,v in d.items() if hasattr(v,'shape')}); out['lens_L']=np.append(d['bcents_act'],d['bcents_planck'])
    for m,t in T.items(): out[m+'/lensbin']=fl.pred(t)
    de=L.o['desi']; L.prov.p=q
    out['desi_z']=np.asarray(de.data['z']); out['desi_obs']=np.asarray(de.data['observable']).astype(str); out['desi_v']=np.asarray(de.data['value'],float); out['desi_err']=np.sqrt(np.diag(de.cov))
    for m,t in T.items():
        L.prov.t=t; z=out['desi_z']; DM=(1+z)*L.prov.get_angular_diameter_distance(z); DH=299792.458/L.prov.get_Hubble(z); rd=t['der'][2]
        out[m+'/desi']=np.array([{'DM':a,'DH':b,'DV':(c*a*a*b)**(1/3)}[o.split('_')[0]]/rd for a,b,c,o in zip(DM,DH,z,out['desi_obs'])])
    np.savez(HERE+'/residuals.npz',**out)
