"""Why the released binned likelihood is weak on f_tau: the two double-cascade events"""
import json; from hese_like import *
D=H+'/src/hese/'; o=json.load(open(D+'HESE_data.json')); k=[i for i,m in enumerate(o['recoMorphology']) if m==2]
print('double cascades in data (E,L):',[(round(o['recoDepositedEnergy'][i]/1e3,1),round(o['recoLength'][i],1)) for i in k])
nE=int(z['nE']); full=np.where(use)[0]; dc=full>=20*nE
F=const(1/3,1/3,1/3); i=int(np.argmin(abs(G-2.9))); w=W[i]; w2=W2[i]; N=6.4
print('expected double cascades at norm 6.4, index %.1f, by flavour'%G[i],[round(float(N*w[:,dc,f].sum()),2) for f in range(3)],'conv %.2f prompt %.2f muon %.2f'%tuple(BG[q][dc].sum() for q in('conv','prompt','muon')))
for b in np.where(dc&(K>0))[0]:
    s=[float(N*w[:,b,f].sum()) for f in range(3)]; e=[float(N*w2[:,b,f].sum()**.5) for f in range(3)]
    print(' bin of event: L bin %d E bin %d, expected by flavour'%divmod(full[b]-20*nE,nE),['%.2e+-%.0e'%q for q in zip(s,e)],'conv %.1e'%BG['conv'][b],'tau fraction %.2f'%(s[2]/(sum(s)+BG['conv'][b])))
for f in ((1/3,1/3,1/3),(.5,.5,0)):
    l,p=profile(const(*f),full=True); T=templates(const(*f)); print(f,'lnL %.3f'%l,np.round(p,2))
    # split by morphology
    import hese_like as h
    g=(p[1]-G[0])/.1; j=int(g); a=g-j; mu=p[0]*(T[0][j]*(1-a)+T[0][j+1]*a)+p[2]*BG['conv']+p[3]*BG['prompt']+p[4]*BG['muon']; s2=p[0]**2*(T[1][j]*(1-a)+T[1][j+1]*a)+p[2]**2*BG['conv2']+p[3]**2*BG['prompt2']+p[4]**2*BG['muon2']
    from scipy.special import gammaln
    m=mu>0; al=np.where(m,mu**2/np.where(m,s2,1)+1,1); be=np.where(m,mu/np.where(m,s2,1),1); L=np.where(m,al*np.log(be)+gammaln(al+K)-(al+K)*np.log1p(be)-gammaln(al)-gammaln(K+1),0); Pn=np.where(m,K*np.log(np.where(m,mu,1))-mu,0)
    ca=full<10*nE; tr=(full>=10*nE)&~dc; print('   L_eff by cascade/track/double:',[round(L[q].sum(),2) for q in(ca,tr,dc)],' Poisson:',[round(Pn[q].sum(),2) for q in(ca,tr,dc)],'expected',[round(mu[q].sum(),2) for q in(ca,tr,dc)])
