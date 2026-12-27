"""Data-file checks: DESI DR2 table, DESI-only fit, SN-only Omega_m, low-l EE tau posteriors, lensing data, CLASS inputs. 1 thread."""
import sys; sys.path.insert(0,__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/cosmology/setup')
from fitlib import *
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import minimize
B=PK+'/data/bao_data/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_'
rows=[l.split() for l in open(B+'mean.txt') if l[0]!='#']; C=np.loadtxt(B+'cov.txt'); v=np.array([float(r[1]) for r in rows]); z=np.array([float(r[0]) for r in rows]); k=[r[2] for r in rows]
print('DESI file:'); s=np.sqrt(np.diag(C))
for i in range(13):
    r=[C[i,j]/s[i]/s[j] for j in range(13) if j!=i and C[i,j]!=0]; print('  z=%.3f %s %.3f +- %.3f  r=%s'%(z[i],k[i],v[i],s[i],np.round(r,3)))
def dist(om,zz,ok=0):  # flat LCDM, massless-like radiation neglected -> include Omega_r=4.15e-5/h2 with h=.68
    zg=np.linspace(0,2.6,4001); E=np.sqrt(om*(1+zg)**3+9.0e-5*(1+zg)**4+1-om-9.0e-5); dc=np.concatenate([[0],cumulative_trapezoid(1/E,zg)]); return np.interp(zz,zg,dc),np.interp(zz,zg,1/E)
def desi(p):
    om,hr=p; a=2997.92458/hr; dm,dh=dist(om,z); t=np.array([{'DV':(q*m*m*h)**(1/3.),'DM':m,'DH':h}[n[:2]]*a for q,m,h,n in zip(z,dm,dh,k)]); d=v-t; return d@np.linalg.solve(C,d)
r=minimize(desi,[.3,101.],method='Nelder-Mead'); H=np.zeros((2,2)); e=np.array([2e-3,.2])
for i in range(2):
    for j in range(2):
        f=lambda a,b:desi(r.x+a*e*np.eye(2)[i]+b*e*np.eye(2)[j]); H[i,j]=(f(1,1)-f(1,-1)-f(-1,1)+f(-1,-1))/(8*e[i]*e[j])
print('DESI only: Omega_m %.4f h r_d %.2f chi2 %.2f errors'%(*r.x,r.fun),np.sqrt(np.diag(np.linalg.inv(H))),flush=True)
class P:
    def get_angular_diameter_distance(s,zz): return dist(s.om,np.atleast_1d(zz))[0]/(1+np.atleast_1d(zz))*2997.92458/.7
    def get_param(s,n): return 0.
for key in ('pantheonplus','desdovekie'):
    L=Likes([key]); o=L.o[key]; o.provider=P(); X=np.arange(.24,.44,.01); c=[]
    for om in X: o.provider.om=om; c.append(-2*float(np.squeeze(o.logp())))
    p=np.polyfit(X,c,4); g=np.linspace(X[0],X[-1],4001); y=np.polyval(p,g); w=np.exp(-.5*(y-y.min())); m=(w*g).sum()/w.sum(); print(key,'N=%d'%len(o.zcmb),'Omega_m min %.4f mean %.4f +- %.4f  chi2min %.2f'%(g[y.argmin()],m,((w*(g-m)**2).sum()/w.sum())**.5,y.min()),'z min %.4f'%o.zcmb.min(),flush=True)
