from nb import *
G=Model(); G2=Model(lg=40,ln=80); xo=np.log([1.2e-5,1e-4,9e-4,1e-2,.1,1])
for i,k in ((3,1e-3),(6,.01),(9,.1),(11,.3)):
    a=REF[f'pt{i}_a']; c=lambda n:np.interp(xo,np.log(a),REF[f'pt{i}_{n}']); r=gi(G2.run(k,xo,rtol=1e-9,atol=1e-10,kt0=1e-3),k,G2,xo); print('k',k)
    pr=lambda s,d:print(f'{s:22s}','phi',' '.join('%+.1e'%v for v in d['phi']/r['phi']-1),'dc',' '.join('%+.1e'%v for v in d['dc']/r['dc']-1),'res %.0e'%abs(d['res00']).max() if 'res00' in d else '')
    pr('CLASS',dict(phi=c('phi'),dc=c('delta_cdm')))
    for s,M,kw in (('def',G,{}),('rtol1e-8',G,dict(rtol=1e-8,atol=1e-9)),('kt0 1e-2',G,dict(rtol=1e-8,atol=1e-9,kt0=1e-2)),('kt0 1e-4',G,dict(rtol=1e-8,atol=1e-9,kt0=1e-4)),('a0=1e-8',G,dict(rtol=1e-8,atol=1e-9,a0=1e-8)),('leading ic',G,dict(rtol=1e-8,atol=1e-9,flags=2))): pr(s,gi(M.run(k,xo,**kw),k,M,xo))
