"""posteriors. usage: posts.py <massless|mnu> <early|late> <dataset> <hor|gr|eta0> <cut or -> [nstep] [des full 0/1]; output post/<name>.json,.npz"""
from pubfit import *
def go(m,w,data,mode,cut=None,nstep=6000,full=False,seed=0,emu=None,save=True):
    e=emu or PEmu(m,w); des='gauss'
    if full: from desemu import DesFull; des=DesFull()
    P=PPost(e,data,gr=mode=='gr',eta0=mode=='eta0',cut=cut,des=des); t=time.time(); S,V,c=run_chain(P,nstep=nstep,seed=seed); r=summary(P,S,V); r.update(c,t=time.time()-t)
    n='%s_%s_%s_%s%s%s'%(m,w,data,mode,'' if cut is None else '_cut%g'%cut,'_desfull' if full else ''); os.makedirs(HERE+'/post',exist_ok=True)
    if save: json.dump(r,open(HERE+'/post/%s.json'%n,'w'),indent=1); np.savez_compressed(HERE+'/post/%s.npz'%n,Y=S[::4].astype('f4'),V=V[::4].astype('f4'))
    g=lambda k:'%s %.4g+-%.2g'%(k,*r[k]); print(n,'R-1 %.3f neff %.0f %.0fs'%(r['Rm1'],r['neff'],r['t']),g('H0'),g('Om'),g('s8'),g('tau'),'chi2min %.2f mean %.2f DIC %.2f'%(r['chi2min'],r['chi2mean'],r['DIC']),*(['lc2_95 %.2f le95 %.2f G95 %.2e al1 %.4f al2 %.2e'%(r['lc2_95'],r.get('le95',0),r['G95'],r.get('al1',0),r.get('al2_95',0)),'lc2 %.1f+-%.1f'%tuple(r['lc2']),'best c2 %.2e eta %.1e'%(r['best']['c2'],r['best']['eta'])] if mode!='gr' else []),*(['mnu95 %.3f'%r['mnu95']] if 'mnu95' in r else []),flush=True); return r
if __name__=='__main__':
    a=sys.argv; go(a[1],a[2],a[3],a[4],None if a[5]=='-' else float(a[5]),int(a[6]) if len(a)>6 else 6000,len(a)>7 and a[7]=='1')
