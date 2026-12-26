import json,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from analyse import *
BL,OR,AQ,GR='#257de0','#f47230','#00b894','#666666'; INK='#191919'
plt.rcParams.update({'font.size':9,'axes.edgecolor':'#999999','axes.labelcolor':INK,'xtick.color':GR,'ytick.color':GR,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'lines.linewidth':2,'pdf.fonttype':42})
R=json.load(open(HERE+'/results.json'))['posteriors']; os.makedirs(HERE+'/fig',exist_ok=True)
def sv(f,n): f.savefig(HERE+'/fig/'+n+'.pdf',bbox_inches='tight'); f.savefig(HERE+'/fig/'+n+'.png',dpi=170,bbox_inches='tight'); plt.close(f)
def cv(k): c=R[k]['curve']; return np.array(c['c2']),np.array(c['lnL'])
# 1: marginal likelihood of c2
f,ax=plt.subplots(1,2,figsize=(8.6,3.3),sharey=True)
for a,d in zip(ax,('CMB+desi','P-ACT-L+desi')):
    z0=R[d+'|massless']['lnZ0']
    for m,c,l in (('massless',BL,r'massless $\nu$ + $c_2$'),('m06',OR,r'$0.06$ eV + $c_2$'),('B',AQ,'B (relics)')):
        x,y=cv(d+'|'+m); y=y-y.max(); r=R[d+'|'+m]; k=np.exp(y); lz=y+r['lnZfree']-np.log(np.trapezoid(k,x))-z0; ok=(y>-4.5)&(x<np.quantile(np.load(HERE+'/chains/'+d+'__'+m+'__c2free.npz')['c2'],.998)); ok&=(x>x[0]+1.2e-4) if m=='B' else True; a.plot(1e3*x[ok],lz[ok],color=c,label=l)
        if m=='B': a.axvline(1e3*x[0],color=AQ,lw=1,ls=':'); a.text(1e3*x[0]-.08,-5.6,'stability bound of B',rotation=90,ha='right',va='bottom',fontsize=7.5,color=GR)
    a.axhline(0,color='#cccccc',lw=1,zorder=0); a.set_xlim(0,9); a.set_ylim(-6,3.6); a.set_xlabel(r'$10^3\,c_2$'); a.set_title({'CMB+desi':'Planck NPIPE + ACT lensing + DESI DR2','P-ACT-L+desi':'P-ACT-L + DESI DR2'}[d],fontsize=9,loc='left')
ax[0].set_ylabel(r'$\ln\,[\,Z(c_2)/Z(\mathrm{massless\ GR})\,]$'); ax[1].legend(loc='upper right'); f.tight_layout(); sv(f,'c2_likelihood')
# 2: why the published limit differs. dot-interval of c2 (flat prior) + 95% limits under the published log prior
rows=[('P18','Planck 2018 (TTTEEE+lowE)'),('P18+pr3lens','+ PR3 lensing'),('P18+pr3lens+oldbao','+ PR3 lensing + 6dF, MGS, DR12 BAO'),('P18+pr3lens+pantheon+desy1','+ PR3 lensing + DES Y1$^*$ + Pantheon'),('P18+pr3lens+desi','+ PR3 lensing + DESI DR2'),('P18+actlens+desi','+ ACT lensing + DESI DR2'),('CMB+desi','NPIPE CamSpec + ACT lensing + DESI DR2')]
f,ax=plt.subplots(1,2,figsize=(9,3.7),sharey=True,gridspec_kw=dict(width_ratios=[1.15,1]))
for i,(k,l) in enumerate(rows):
    for s,c,dy in (('',BL,.13),('|late',OR,-.13)):
        n=k+'|massless'+s
        if n not in R: continue
        q=R[n]['flat']['c2']; ax[0].plot([1e3*q['lo95'],1e3*q['hi95']],[-i+dy]*2,color=c,lw=1.2); ax[0].plot([1e3*q['lo68'],1e3*q['hi68']],[-i+dy]*2,color=c,lw=3.5,solid_capstyle='round'); ax[0].plot(1e3*q['med'],-i+dy,'o',ms=6,color=c,mec='w',mew=1)
        ax[1].plot(R[n]['log']['1e-13']['up95'],-i+dy,'<',ms=8,color=c)
for x,t in ((10**-3.2,'published\nlimit'),): ax[1].axvline(x,color=INK,lw=1,ls='--'); ax[1].text(x*1.05,.55,'published, 2005.14705',fontsize=7.5,color=GR,va='center')
ax[0].set_yticks([-i for i in range(len(rows))]); ax[0].set_yticklabels([l for _,l in rows],color=INK); ax[0].set_ylim(-len(rows)+.5,.8); ax[0].set_xlabel(r'$10^3\,c_2$, flat prior in $c_2$ (68%, 95%)'); ax[1].set_xscale('log'); ax[1].set_xlim(2e-4,1.2e-2); ax[1].set_xlabel(r'95% upper limit, flat prior in $\log_{10}c_2\in[-13,0.1]$')
ax[0].plot([],[],color=BL,lw=3.5,label='perturbations evolved from early times'); ax[0].plot([],[],color=OR,lw=3.5,label=r'EFT perturbations switched on at $a=0.01$'); f.legend(*ax[0].get_legend_handles_labels(),loc='upper center',ncol=2,bbox_to_anchor=(.55,1.05)); f.tight_layout(); sv(f,'published_limit')
# 3: published Fig.1 against switch-on times
j=json.load(open(HERE+'/eft/fbcompare.json')); f,ax=plt.subplots(1,2,figsize=(8.6,3.2)); LT,LP=np.array(j['ell_TT']),np.array(j['ell_pp'])
for a,q,L in ((ax[0],'pp',LP),(ax[1],'TT',LT)):
    a.plot(L,j['H1']['published '+q],'o',color=INK,ms=6,mec='w',label='published Fig. 1',zorder=5); a.plot(L,j['H1']['1e-08'][q],color=BL,label=r'EFTCAMB, on at $a=10^{-8}$'); a.plot(L,j['H1']['0.01'][q],color=OR,label=r'EFTCAMB, on at $a=10^{-2}$'); a.set_xscale('log'); a.xaxis.set_minor_formatter(plt.NullFormatter()); a.set_xticks([2,5,10,20,50]+([100,200,400] if q=='pp' else [])); a.xaxis.set_major_formatter(plt.ScalarFormatter()); a.set_xlabel(r'$\ell$'); a.axhline(0,color='#cccccc',lw=1,zorder=0)
ax[0].set_title(r'$C_\ell^{\phi\phi}$, change against $\Lambda$CDM (%)',fontsize=9,loc='left'); ax[1].set_title(r'$C_\ell^{TT}$, change against $\Lambda$CDM (%)',fontsize=9,loc='left'); ax[0].legend(fontsize=8,loc='upper left',bbox_to_anchor=(0,.98)); ax[0].set_ylim(-.5,16); f.suptitle(r'model H1: $\lambda-1=0.004$, $\eta=0.01$',fontsize=9,x=.99,ha='right'); f.tight_layout(); sv(f,'published_spectra')
# 4: published log posterior against a converged one
b=json.load(open(HERE+'/eft/fbpost.json')); f,ax=plt.subplots(1,2,figsize=(8.6,3.1),sharey=True); x=np.linspace(-13,.1,2621)
for a,(n,k) in zip(ax,(('BKP','P18'),('BKP+lens+DES+Pth','P18+pr3lens+pantheon+desy1'))):
    bx=np.array(b[n]['x']); k9=(bx>-12.5)&(bx<0); a.plot(bx[k9],np.array(b[n]['p'])[k9]/np.trapezoid(b[n]['p'],b[n]['x']),color=INK,label='published Fig. 4')
    for s,c,l in (('',BL,'this work, early switch-on'),('|late',OR,r'this work, on at $a=0.01$')):
        cc,y=cv(k+'|massless'+s); p=np.exp(np.interp(10**x,cc,y,right=-60)); g=np.exp(-.5*((x[:,None]-x[None])/.6)**2); p=(g*p).sum(1)/g.sum(1); a.plot(x,p/np.trapezoid(p,x),color=c,label=l)
    a.set_xlabel(r'$\log_{10}(\lambda-1)$'); a.set_title({'BKP':'Planck 2018 (published: + BK15)','BKP+lens+DES+Pth':'+ lensing + DES Y1 + Pantheon'}[n],fontsize=9,loc='left')
ax[0].set_ylabel('posterior density per dex\n(ours smoothed by 0.6 dex)'); ax[0].legend(fontsize=8,loc='upper left'); ax[0].set_ylim(0,None); f.tight_layout(); sv(f,'published_posterior')
# 5: H0, sigma8, S8, tau
f,ax=plt.subplots(1,5,figsize=(9.4,2.9),sharey=True); ms=[('c2=0','massless',GR,'massless GR'),('flat','massless',BL,r'massless + $c_2$'),('c2=0','m06',GR,'0.06 eV'),('flat','m06',OR,r'0.06 eV + $c_2$'),('flat','B',AQ,'B')]
for a,(p,l) in zip(ax,(('H0',r'$H_0$'),('Om',r'$\Omega_m$'),('sigma8',r'$\sigma_8$'),('S8',r'$S_8$'),('tau',r'$\tau$'))):
    for i,(w,m,c,n) in enumerate(ms):
        for d,mk,dy in (('CMB+desi','o',.14),('P-ACT-L+desi','s',-.14)): q=R[d+'|'+m][w][p]; a.plot([q['lo95'],q['hi95']],[-i+dy]*2,color=c,lw=1); a.plot([q['lo68'],q['hi68']],[-i+dy]*2,color=c,lw=3); a.plot(q['med'],-i+dy,mk,color=c,ms=6,mec='w')
    a.set_xlabel(l); a.xaxis.set_major_locator(plt.MaxNLocator(3))
ax[0].set_yticks([-i for i in range(5)]); ax[0].set_yticklabels([m[3] for m in ms],color=INK); ax[0].plot([],[],'o',color=INK,label='CMB + DESI'); ax[0].plot([],[],'s',color=INK,label='P-ACT-L + DESI'); f.legend(*ax[0].get_legend_handles_labels(),loc='upper center',ncol=2,bbox_to_anchor=(.5,1.05)); f.tight_layout(); sv(f,'parameters')
