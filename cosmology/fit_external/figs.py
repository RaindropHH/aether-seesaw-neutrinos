import re,json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C=['#257de0','#f47230','#00b894','#f2a600']; INK='#0b0b0b'; G='#666666'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','xtick.color':G,'ytick.color':G,'axes.labelcolor':INK,'figure.facecolor':'#ffffff','axes.facecolor':'#ffffff','legend.frameon':False})
W=json.load(open('out/a5_wkb.json')); fig,ax=plt.subplots(1,2,figsize=(10,4),sharey=True)
for a,b,cc,cw in ((ax[0],'B',2.4698e-3,3.480e-3),(ax[1],'A',2.8028e-4,3.583e-4)):
    d=sorted((float(k.split()[1]),v) for k,v in W.items() if k[0]==b); x=np.array([q[0] for q in d])
    for i,(key,lab) in enumerate((('c1_N1','growth below e'),('c1_N7','growth below e$^7$'))):
        y=np.array([q[1][key][0] for q in d]); m=y>1.5e-10; a.semilogy(x[m]*1e3,y[m],'-o',color=C[i],lw=2,ms=5,label='smallest $c_1$: '+lab)
    a.axhline(2e-7,color=C[2],lw=1.5,label='$c_1=c_{14}=2\\times10^{-7}$ (luminal spin-1)')
    a.axvline(cc*1e3,color=G,lw=1); a.axvline(cw*1e3,color=G,lw=1,ls='--'); a.set_xlim(cc*.985e3,cw*1.04e3); a.set_ylim(1e-10,1e-2); a.set_xlabel('$10^3\\,c_2$'); a.set_title('Benchmark '+b+': solid line khronon bound, dashed $c_1\\to0$ bound',fontsize=9,loc='left')
ax[0].set_ylabel('$c_1$'); ax[0].legend(fontsize=8,loc='lower left'); fig.tight_layout(); fig.savefig('fig/vector_c1.png',dpi=160)
R=json.load(open('out/c1_growth.json')); N=['LCDM .06 eV','massless','massless+c2','B x=1e-4']; L=['ΛCDM .06 eV','massless ν','massless ν + $c_2$=2.5e-3','B, $c_2$=2.47e-3']
fig,ax=plt.subplots(1,2,figsize=(11,4.4),gridspec_kw=dict(width_ratios=[1.15,1]))
src=open('c2_chi2.py').read(); WL=eval(re.search(r'WL=(\{.*?\})\nO=',src,re.S).group(1)); a=ax[0]
for i,(w,(m,u,l)) in enumerate(WL.items()): a.errorbar(m,-i,xerr=[[l],[u]],fmt='o',color=INK,ms=6,lw=1.5)
a.set_yticks(-np.arange(len(WL)),[re.sub(r' \(.*','',w) for w in WL],color=INK,fontsize=8)
for c,n,t in zip(C,N,L): a.axvline(R[n]['S8'],color=c,lw=2,label=t+' : %.3f'%R[n]['S8'])
a.set_xlim(.738,.842); a.set_xlabel('$S_8$ (68% ranges; lines: CMB+DESI best fits)'); a.legend(fontsize=8,loc='upper left',bbox_to_anchor=(0,1.24),ncol=2)
a=ax[1]; z=np.array([.15,.295,.38,.51,.698,.85,.919,1.317,1.48])
for c,n,t in zip(C,N,L): a.plot(z,[R[n]['fs8'][str(q)] for q in z],color=c,lw=2)
S=[(.15,.53,.16),(.38,.497,.045),(.51,.459,.038),(.698,.473,.041),(.85,.315,.095),(1.48,.462,.045)]; D=[(.295,.3772,.0941),(.51,.5136,.0643),(.706,.4836,.0530),(.919,.4222,.0473),(1.317,.3767,.0374),(1.491,.4349,.0445)]
a.errorbar([s[0] for s in S],[s[1] for s in S],[s[2] for s in S],fmt='o',color=INK,ms=6,lw=1.2,label='SDSS DR7–DR16 BAO+RSD'); a.errorbar([s[0]+.012 for s in D],[s[1] for s in D],[s[2] for s in D],fmt='s',mfc='#ffffff',color=G,ms=6,lw=1.2,label='DESI DR1 ShapeFit ($f\\sigma_{s8}$)')
a.set_xlabel('z'); a.set_ylabel('$f\\sigma_8$'); a.legend(fontsize=8); fig.tight_layout(); fig.savefig('fig/growth.png',dpi=160)
