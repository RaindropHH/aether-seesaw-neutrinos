"""hypothesis x published statistic. For each published number: median and 95% range expected if the chains hold N_eff independent samples of the computed posterior; two-sided tail probability of the published value.
usage: compare.py <N_eff> <hyp list: early late earlyfix ...>  -> compare_N<N>.json"""
import sys,json,os,numpy as np; HERE=os.path.dirname(os.path.abspath(__file__)); N=int(sys.argv[1]); H=sys.argv[2:]
PUB={('massless','BKP'):dict(lc2_mean=-5.7,leta_95=-2.8,al1_95=-.008,al2_95=67,G_95=.35e-2,H0=67.59,Om=.313,s8=.826,dH0=67.59-67.80,dOm=.313-.310,ds8=0.,dDIC=6.1,sdH0=.64,sds8=.008),
 ('massless','BKP+lens+DES+Pth'):dict(lc2_95=-3.2,leta_95=-2.7,al1_95=-.008,al2_95=1.e6,G_95=.19e-2,H0=68.74,Om=.298,s8=.819,dH0=68.74-68.80,dOm=.001,ds8=0.,dDIC=3.7,sdH0=.47,sds8=.006),
 ('massless','BKP+lens+DES+JLA'):dict(lc2_95=-3.1,leta_95=-2.9,al1_95=-.010,al2_95=2.85e6,G_95=.27e-2,H0=68.71,Om=.298,s8=.820,dH0=68.71-68.81,dOm=.001,ds8=.001,dDIC=3.9,sdH0=.47,sds8=.006),
 ('mnu','BKP'):dict(al1_95=-.006,al2_95=180.,G_95=.44e-2,leta_mean=-6.9,H0=67.09,Om=.319,s8=.818,dH0=67.09-67.11,dOm=0.,ds8=.007,dDIC=-.4,mnu_95=.125,sdH0=.66,sds8=.011),
 ('mnu','BKP+lens+DES+Pth'):dict(lc2_95=-2.8,al1_95=-.008,al2_95=4.8e3,G_95=.22e-2,leta_mean=-6.0,H0=68.26,Om=.303,s8=.810,dH0=68.26-68.31,dOm=0.,ds8=.001,dDIC=.7,mnu_95=.130,sdH0=.57,sds8=.009),
 ('mnu','BKP+lens+DES+JLA'):dict(lc2_95=-2.8,al1_95=-.007,al2_95=2.8e5,G_95=.28e-2,leta_mean=-7.0,H0=68.25,Om=.303,s8=.810,dH0=68.25-68.28,dOm=0.,ds8=.001,dDIC=4.1,mnu_95=.165,sdH0=.66,sds8=.011)}
SUF='_desfull'; rng=np.random.default_rng(0); O={}
def J(p): return json.load(open(HERE+'/'+p))
for (m,d),pub in PUB.items():
    sf='' if d=='BKP' else SUF
    print('\n==== %s neutrinos, %s'%('massless' if m=='massless' else 'massive',d)); print('%-9s %10s'%('stat','published'),*['%34s'%h for h in H]); tab={}
    for h in H:
        if not os.path.exists(HERE+'/sim/%s_%s_%s_hor%s_N%d.json'%(m,h,d,sf,N)): tab[h]={}; continue
        g=J('post/%s_%s_%s_gr%s.json'%(m,'late',d,sf)); a=J('post/%s_%s_%s_hor%s.json'%(m,h,d,sf)); s=J('sim/%s_%s_%s_hor%s_N%d.json'%(m,h,d,sf,N)); n=len(s['H0_mean']); t={k:np.array(s[k]) for k in ('lc2_95','leta_95','al1_95','al2_95','G_95','lc2_mean','leta_mean','mnu_95') if k in s}
        for k in ('H0','Om','s8'): t[k]=np.array(s[k+'_mean']); t['d'+k]=t[k]-g[k][0]-rng.normal(size=n)*g[k][1]/np.sqrt(N)   # LCDM chain given the same N
        t['sdH0']=np.array(s['H0_sd']); t['sds8']=np.array(s['s8_sd'])
        t['dDIC']=2*np.array(s['chi2mean'])-a['chi2min']-(2*g['chi2mean']-g['chi2min'])-2*rng.normal(size=n)*np.sqrt(2*7./N); tab[h]=t
    for k,p in pub.items():
        c=[]
        for h in H:
            x=tab[h].get(k)
            if x is None: c.append('%34s'%'-'); continue
            q=np.quantile(x,[.5,.025,.975]); f=(np.mean(x<p)+.5*np.mean(np.isclose(x,p))); pv=2*min(f,1-f); O['%s|%s|%s|%s'%(m,d,k,h)]=dict(pub=p,med=q[0],lo=q[1],hi=q[2],pval=float(pv)); c.append('%34s'%('%.4g [%.4g,%.4g] p=%.2f'%(*q,pv)))
        print('%-9s %10.4g'%(k,p),*c)
json.dump(O,open(HERE+'/compare_N%d.json'%N,'w'),indent=1)
