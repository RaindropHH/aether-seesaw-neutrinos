"""What a thermal S population does: exact E_+ branch, T_S/T_nu=(10.75/106.75)^(1/3).  (1) share of the energy shift lost, against z; (2) smallest stable c2; (3) numbers of existing fits."""
import numpy as np,json,sys,glob
R=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology'; sys.path[:0]=[R+'/validation',R+'/setup']
from aefit import mprime,c2crit
y,w=np.polynomial.laguerre.laggauss(40); f=w*np.exp(y)*y**2/(np.exp(y)+1); I2=1.5*1.2020569; I3=7*np.pi**4/120; r=10.75/106.75; tS=r**(1/3); T0=1.682508e-4; d=.01
def E(p,m,s): R_=np.sqrt((d*p/2)**2+m*m); return p*(1+d/2)+s*R_
for n,ms,nS in (('A',mprime(0.),2),('B',mprime(.1),3)):
    print(n,'mprime [meV]',np.round(ms*1e3,2)); ms=ms[ms>1e-9]
    for z in (0,10,100,1100,3000,1e4):
        T=T0*(1+z); a=sum((f*(E(y*T,m,-1)-y*T)).sum() for m in ms); b=sum(r*(f*(E(y*T*tS,m,1)-y*T*tS*(1+d))).sum() for m in ms); print('   z=%6g: shift per nu, summed %.5f eV ; S part/|nu part| = %.3f'%(z,a/I2,-b/a))
    # stability: W0 of both populations; W0=-(1/3)<D eps w> as in aefit, E+ branch: shift s-> eps=y-s with s=-(a x)^2/(..) for +
    def c2(withS):
        yl,wl=np.polynomial.laguerre.laggauss(24); f0=1/(np.exp(yl)+1); W=wl*np.exp(yl)*yl**2*f0/I3; D=-yl/(1+np.exp(-yl)); onu=2.4729793e-5*7/8*(4/11)**(4/3)*3.044/3; la=np.linspace(-np.log(3e4),0,1500); A=np.exp(la)[:,None]; rho=0; w0=0
        full=mprime(0.) if n=='A' else mprime(.1)
        for m in full:
            for br in ((-1,1,1),)+(((1,tS,r**(4/3)),) if withS and m>1e-9 else ()):
                sg,t,om=br; x=m/(T0*t); Rt=np.sqrt((d*yl/2)**2+(A*x)**2); e=yl*(1+d/2)+sg*Rt; v=1+d/2+sg*(d*d*yl/4)/Rt; q=(yl-e*v)/yl   # w=1-vE/p
                rho=rho+onu*om*(W*(e+yl*v/3)).sum(1); w0=w0-onu*om/3*(W*D*e*q).sum(1)
        X=2/3*w0/((.02237+.12)*A[:,0]+4/3*2.4729793e-5+rho); xm=X.max(); return xm/(1-1.5*xm)
    print('   smallest c2: no S %.3e (aefit %.3e) ; with thermal S %.3e ; approximation mprime->.9 mprime %.3e'%(c2(0),c2crit(.02237,.12,0. if n=='A' else .1,N_ncdm=3),c2(1),c2crit(.02237,.12,N_ncdm=3,mprime_eV=.9*(mprime(0.) if n=='A' else mprime(.1)))))
c=lambda p:json.load(open(p))['chi2_total_smooth_lowE']; F=json.load(open(R+'/final/final_numbers.json'))['main_table']['data']
print('\nchi2 differences'); 
for D,k in (('CMB+DESI','CMB+desi'),('P-ACT-L+DESI','P-ACT-L+desi')):
    x={a:F[D]['chi2'][a]['chi2'] for a in ('m06','massless','c2','m06+c2','B','A bound')}; bt=c(R+'/referee_physics/results/%s_B_S_thermalised.json'%k)
    print(' ',D,'B thermal S minus: B %.2f, 0.06 eV %.2f, massless %.2f, massless+c2 %.2f, 0.06eV+c2 %.2f'%tuple(bt-x[a] for a in ('B','m06','massless','c2','m06+c2')))
    for g in sorted(glob.glob('fits/%s__*'%k)): v=c(g); j=json.load(open(g)); print('     %-40s chi2 %.2f (c2=%.2e): minus massless %.2f, minus massless+c2 %.2f, minus A bound %.2f, minus 0.06eV %.2f ; B thermal minus this %.2f'%(g[5:],v,j['c2'],v-x['massless'],v-x['c2'],v-x['A bound'],v-x['m06'],bt-v))
