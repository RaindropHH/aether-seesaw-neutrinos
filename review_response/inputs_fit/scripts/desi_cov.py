"""DESI DR2: released covariance (used in the fits) against the errors and correlations printed in the BAO table of 2503.14738. Effect on DESI chi2 at the best fits.
Distances: flat model with the CLASS Omega_m and H0 r_d of each stored best fit. Check: file covariance must reproduce the stored DESI chi2."""
import json,numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import minimize
F=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/cosmology'; B=F+'/packages/data/bao_data/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_'
rows=[l.split() for l in open(B+'mean.txt') if l[0]!='#']; C=np.loadtxt(B+'cov.txt'); v=np.array([float(r[1]) for r in rows]); z=np.array([float(r[0]) for r in rows]); k=[r[2] for r in rows]
S=[.075,.167,.425,.177,.330,.152,.193,.318,.221,.760,.516,.101,.531]; R=[-.459,-.404,-.416,-.434,-.500,-.431]; T=np.diag(np.square(S))
for i,r in enumerate(R): a,b=1+2*i,2+2*i; T[a,b]=T[b,a]=r*S[a]*S[b]
def model(om,hr,h):
    g=np.linspace(0,2.6,6001); w=4.18e-5/h**2; E=np.sqrt(om*(1+g)**3+w*(1+g)**4+1-om-w); d=np.concatenate([[0],cumulative_trapezoid(1/E,g)]); dm,dh=np.interp(z,g,d),np.interp(z,g,1/E); a=2997.92458/hr
    return np.array([{'DV':(q*m*m*x)**(1/3.),'DM':m,'DH':x}[n[:2]]*a for q,m,x,n in zip(z,dm,dh,k)])
c=lambda t,M:(v-t)@np.linalg.solve(M,v-t)
for M,n in ((C,'file'),(T,'table')):
    r=minimize(lambda p:c(model(p[0],p[1],.68),M),[.3,101.],method='Nelder-Mead'); print(n,'DESI-only best fit Omega_m %.4f h r_d %.2f chi2 %.2f'%(*r.x,r.fun))
for d in ('CMB+desi','P-ACT-L+desi'):
    O={}
    for m in ('massless__','m06__','c2__free','B__x=0.0001'):
        try: r=json.load(open(F+'/fit_profiles/results/'+d+'__hm15__'+m+'.json'))
        except FileNotFoundError: r=json.load(open(F+'/final/results/pact-sr2-act+desi__c2.json'))
        D=r['derived']; h=D['H0']/100; t=model(D['Omega_m'],h*D['rdrag'],h); O[m]=(c(t,C),c(t,T)); print(d,'%-12s stored %.2f  file cov %.2f  table cov %.2f'%(m,r['chi2']['desi'],*O[m]))
    for m in list(O)[1:]: print('   %s - massless: file %.2f table %.2f  change %+.2f'%(m,*(O[m][i]-O['massless__'][i] for i in (0,1)),(O[m][1]-O['massless__'][1])-(O[m][0]-O['massless__'][0])))
