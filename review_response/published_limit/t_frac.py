"""fraction of simulated chains (N_eff independent samples) that give the published limits, from sim/*.json"""
import json,glob,numpy as np
for d,(l,G,h) in {'BKP_hor':(None,.0035,.64),'BKP+lens+DES+Pth_hor_desfull':(-3.2,.0019,.47),'BKP+lens+DES+JLA_hor_desfull':(-3.1,.0027,.47)}.items():
    for w in ('late','mid','early','earlyfix'):
        for N in (30,60,120,250):
            try: s=json.load(open('sim/massless_%s_%s_N%d.json'%(w,d,N)))
            except OSError: continue
            a,b,c,q=(np.array(s[k]) for k in ('lc2_95','G_95','H0_sd','lc2_q95')); print(d[:20],w,N,'n',len(a),'' if l is None else 'P(log c2 limit<=publ+.05): GetDist %.3f, sample quantile %.3f'%((a<=l+.05).mean(),(q<=l+.05).mean()),'P(G limit<=publ+5e-5) %.3f'%(b<=G+5e-5).mean(),'mean log c2>=-5.75: %.3f'%(np.array(s['lc2_mean'])>=-5.75).mean())
