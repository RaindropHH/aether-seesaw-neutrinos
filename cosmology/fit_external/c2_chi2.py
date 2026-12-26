"""chi2 of the four best fits against S8 (Gaussian, split errors) and RSD."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json,numpy as np; F=CROOT; D=F+'/packages/data/bao_data/'
R=json.load(open('out/c1_growth.json')); N=list(R)
WL={'KiDS-Legacy shear (2503.19441)':(.815,.016,.021),'DES Y6 shear NLA (2602.10065)':(.798,.014,.015),'DES Y6 shear TATT (2602.10065)':(.783,.019,.015),'DES Y6 3x2pt (2601.14559)':(.789,.012,.012),'HSC Y3 shear, DESI n(z) (2511.18134v5)':(.804,.019,.018),'HSC Y3 shear Cl orig. (2304.00701)':(.776,.032,.033),'DES Y3 3x2pt (2105.13549)':(.776,.017,.017),'DES Y3+KiDS-1000 shear (2305.17173)':(.790,.018,.014)}
O={'WL':{},'RSD':{}}; print('S8:',{n:round(R[n]['S8'],4) for n in N})
for w,(m,u,l) in WL.items(): O['WL'][w]={n:((R[n]['S8']-m)/(u if R[n]['S8']>m else l))**2 for n in N}
ld=lambda f:np.array([[float(x.split()[0]),float(x.split()[1])] for x in open(D+f)])
g=lambda n,q,z:R[n][q][str(z)]
def sdss(n,full):
    v=ld('sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8.dat')[:,1]; C=np.loadtxt(D+'sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8_covtot.txt'); q=ld('sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8.dat')[:,1]; Q=np.loadtxt(D+'sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8_covtot.txt')
    from scipy.linalg import block_diag
    v=np.r_[v,q]; C=block_diag(C,Q); t=np.r_[[g(n,a,z) for z in (.38,.51,.698,1.48) for a in ('DM','DH','fs8')]]; r=v-t; i=np.arange(2,12,3); j=np.setdiff1d(np.arange(12),i)
    m=lambda s:r[s]@np.linalg.solve(C[np.ix_(s,s)],r[s]); extra=((g(n,'fs8',.15)-.53)/.16)**2+((g(n,'fs8',.85)-.315)/.095)**2
    return (m(np.arange(12))-m(j) if full else m(i))+extra
O['RSD']['SDSS DR7-16 f s8, 6 points, marginal over DM,DH (2007.08991 T.III + public cov)']={n:sdss(n,0) for n in N}
O['RSD']['SDSS same, conditional on each model\'s DM,DH (LRG/QSO blocks)']={n:sdss(n,1) for n in N}
DE=[(.295,.377174,88.510877),(.51,.513635,41.295470),(.706,.483623,28.119682),(.919,.422164,22.370314),(1.317,.376715,13.997473),(1.491,.434858,19.785658)]
DB=[(.295,.396326,80.924891),(.51,.547632,35.284297),(.706,.479541,23.061044),(.919,.438454,17.011310),(1.317,.372661,11.811326),(1.491,.436849,21.028703)]
O['RSD']['DESI DR1 ShapeFit f s_s8, 6 points, marginal (2411.12021 App. A)']={n:sum((g(n,'fss8',z)-f)**2/(c*1e-4) for z,f,c in DE) for n in N}
O['RSD']['DESI DR1 ShapeFit+BAO f s_s8, marginal']={n:sum((g(n,'fss8',z)-f)**2/(c*1e-4) for z,f,c in DB) for n in N}
for s in O:
    print('\n%-82s'%s,' '.join('%11s'%n for n in N))
    for w in O[s]: print('%-82s'%w,' '.join('%11.2f'%O[s][w][n] for n in N))
naive={n:sum(O['WL'][w][n] for w in list(WL)[:2]+[list(WL)[4]]) for n in N}; print('\nnaive sum KiDS-Legacy + DES Y6 shear NLA + HSC Y3(DESI nz), overlaps ignored:',{n:round(v,2) for n,v in naive.items()})
O['naive_WL_sum']=naive
print('\nDelta chi2 (model - reference):')
for s in ('WL','RSD'):
    for w in O[s]: print('  %-80s'%w,' '.join('%s-%s %+.2f;'%(a,b,O[s][w][a]-O[s][w][b]) for a,b in (('B x=1e-4','LCDM .06 eV'),('B x=1e-4','massless'),('B x=1e-4','massless+c2'))))
print('\nf sigma8(0.51):',{n:round(R[n]['fs8']['0.51'],4) for n in N}); json.dump(O,open('out/c2_chi2.json','w'),indent=1)
