"""figures (pdf+png) from results/*.json and residuals.npz"""
import os; os.environ['OMP_NUM_THREADS']='1'
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
from scipy.interpolate import PchipInterpolator as Interp
from table import rows
INK='#191919';INK2='#666666';BL,OR,AQ,VI='#257de0','#f47230','#00b894','#6a4ce2'
plt.rcParams.update({'font.size':10,'axes.edgecolor':'#9c9c9c','axes.labelcolor':INK,'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':'#ececec','grid.linewidth':.8,'axes.axisbelow':True,'lines.linewidth':2,'legend.frameon':False,'mathtext.fontset':'cm','savefig.dpi':200})
O=rows(); G={}
for r in O: G.setdefault((r['data'],r['nl']),[]).append(r)
def pick(d,m,nl='hm15'):  # repeated fits at the same c2 (within 1%): keep the lowest chi2
    o=[]
    for r in sorted([r for r in G.get((d,nl),[]) if r['model']==m and not r['coord'].startswith('start')],key=lambda r:r['c2']):
        if o and abs(r['c2']/o[-1]['c2']-1)<.01: o[-1]=min(o[-1],r,key=lambda q:q['chi2'])
        else: o.append(r)
    return o
def one(d,m,nl='hm15',coord=''): return [r for r in G[(d,nl)] if r['model']==m and r['coord']==coord][0]
def save(f,n): f.savefig(n+'.pdf',bbox_inches='tight'); f.savefig(n+'.png',bbox_inches='tight'); plt.close(f)
def curve(ax,x,y,c,mk='o',lab=None,ms=5):
    x,y=np.array(x)*1e3,np.array(y); g=np.linspace(x[0],x[-1],400); ax.plot(g,Interp(x,y)(g),color=c,label=lab,zorder=3); ax.plot(x,y,mk,color=c,ms=ms,mec='w',mew=.8,zorder=4)
def profile(ax,d,ymax,A=True,xmax=8.2,text=True):
    r0=one(d,'massless')['chi2']; m6=one(d,'m06')['chi2']-r0; b=pick(d,'B'); cB=b[0]['c2_crit']*1e3
    ax.axvspan(0,cB,color=OR,alpha=.10,lw=0)
    if A: a=[r for r in pick(d,'A')]; cA=a[0]['c2_crit']*1e3; ax.axvspan(0,cA,color=AQ,alpha=.25,lw=0)
    ax.axhline(0,color=INK2,lw=1); ax.axhline(m6,color=INK2,lw=1,ls=(0,(4,3)))
    t=[one(d,'massless')]+pick(d,'c2'); curve(ax,[r['c2'] for r in t],[r['chi2']-r0 for r in t],BL,'o','massless + $c_2$')
    if A: curve(ax,[r['c2'] for r in a],[r['chi2']-r0 for r in a],AQ,'s','benchmark A')
    curve(ax,[r['c2'] for r in b],[r['chi2']-r0 for r in b],OR,'D','benchmark B')
    ax.set_xlim(0,xmax); ax.set_ylim(-7,ymax); return m6,cB
# 1
f,ax=plt.subplots(figsize=(6.6,4.5)); m6,cB=profile(ax,'CMB+desi',13)
ax.text(2.6,m6+.25,r'$\Lambda$CDM, $\Sigma m_\nu=0.06$ eV',ha='left',color=INK2,fontsize=9); ax.text(2.6,.25,'GR, massless neutrinos',ha='left',color=INK2,fontsize=9)
ax.text(cB-.06,12.6,'B unstable',ha='right',va='top',color=INK,fontsize=9); ax.text(.14,8,'A and B unstable',va='center',ha='center',rotation=90,color=INK,fontsize=9)
ax.set_xlabel(r'$c_2\ [10^{-3}]$'); ax.set_ylabel(r'$\Delta\chi^2$ relative to GR massless'); ax.legend(loc='upper center',bbox_to_anchor=(.62,.98),fontsize=9); save(f,'fig_c2_profile')
# 1b
ds=[('CMB+desi','CMB + DESI'),('CMB','CMB alone'),('P-ACT-L+desi','P-ACT-L + DESI'),('CMB+desi+desdovekie','CMB + DESI + DES-Dovekie'),('CMB+desi+pantheonplus','CMB + DESI + Pantheon+')]
ds=[x for x in ds if (x[0],'hm15') in G and pick(x[0],'B') and len(pick(x[0],'c2'))>1]
f,axs=plt.subplots(1,len(ds),figsize=(3*len(ds),3.3),sharey=True)
for ax,(d,n) in zip(np.atleast_1d(axs),ds):
    profile(ax,d,13,A=False,xmax=6.3); ax.set_title(n,fontsize=10,color=INK); ax.set_xlabel(r'$c_2\ [10^{-3}]$')
np.atleast_1d(axs)[0].set_ylabel(r'$\Delta\chi^2$ rel. to GR massless'); np.atleast_1d(axs)[0].legend(loc='upper left',fontsize=8)
f.text(.5,-.12,r'dashed: $\Lambda$CDM with 0.06 eV.  shaded: benchmark B unstable',ha='center',color=INK2,fontsize=9); save(f,'fig_c2_profile_data')
# 2
R=[r for r in O if r['data']=='CMB+desi' and r['nl']=='hm15' and r['mu0sq'] is not None and not r['coord'].startswith('start') and '+A_L' not in r['model']]; r0=one('CMB+desi','massless')['chi2']; mus=sorted({r['mu0sq'] for r in R})
lo=[[r for r in R if r['mu0sq']==m and r['coord']=='x=0.0001'][0] for m in mus]; be=[min((r for r in R if r['mu0sq']==m),key=lambda r:r['chi2']) for m in mus]
f,(ax,a2)=plt.subplots(2,1,figsize=(6.6,5.6),sharex=True,height_ratios=[2,1]); s=np.sqrt(mus)
a2.set_xlabel(r'$\mu_0^2\ [\mathrm{eV}^2]$ (axis linear in $\mu_0$)')
c2b=min(r['chi2'] for r in pick('CMB+desi','c2'))-r0; m6=one('CMB+desi','m06')['chi2']-r0
for y,t in ((m6,r'$\Lambda$CDM 0.06 eV'),(0,'GR massless'),(c2b,r'massless + best $c_2$')): ax.axhline(y,color=INK2,lw=1,ls=(0,(4,3))); ax.text(.645,y-.15,t,color=INK2,fontsize=9,ha='right',va='top')
ax.plot(s,[r['chi2']-r0 for r in lo],'-o',color=OR,ms=7,mec='w',label=r'$c_2$ at the stability bound'); ax.plot(s,[r['chi2']-r0 for r in be],'-D',color=BL,ms=5,mec='w',label=r'best stable $c_2$')
a2.plot(s,[r['c2']*1e3 for r in lo],'-o',color=OR,ms=7,mec='w'); a2.plot(s,[r['c2']*1e3 for r in be],'-D',color=BL,ms=5,mec='w'); a2.set_ylabel(r'$c_2\ [10^{-3}]$')
ax.set_ylabel(r'$\Delta\chi^2$ relative to GR massless'); ax.set_ylim(-7,15); ax.legend(loc='upper center',fontsize=9,ncol=2); a2.set_xticks(np.sqrt([0,.01,.03,.05,.1,.2,.4])); a2.set_xticklabels(['0','.01','.03','.05','.1 (B)','.2','.4']); save(f,'fig_mu0sq_profile')
# 3
if os.path.exists('residuals.npz'):
    Z=np.load('residuals.npz'); CAL={'LCDM .06 eV':('m06',''),'GR massless':('massless',''),'massless + c2 (best)':('c2','free'),'B, x=1e-4':('B','x=0.0001'),'B, x=1':('B','x=1')}; CAL={m:one('CMB+desi',a,coord=c)['nuis'] for m,(a,c) in CAL.items()}; CAL={m:{'tt':q['A_planck']**2,'ee':q['A_planck']**2*q['calEE']} for m,q in CAL.items()}; ms=[m for m in Z['models']]; ref=ms[0]; st={ms[1]:(VI,'-'),ms[2]:(BL,'-'),ms[3]:(OR,'-'),ms[4]:(OR,(0,(3,2)))}
    f,axs=plt.subplots(2,2,figsize=(11,7)); f.subplots_adjust(hspace=.3,wspace=.24)
    sm=lambda y:np.convolve(np.pad(y,25,'edge'),np.ones(51)/51,'valid')
    for ax,k,t in ((axs[0,0],'tt','TT'),(axs[0,1],'ee','EE')):
        l,d,e=Z['d_'+k]; D=np.interp(l,np.arange(len(Z[ref+'/'+k])),sm(Z[ref+'/'+k])); ax.errorbar(l,100*d/D,100*e/D,fmt='o',color=INK2,ms=4,lw=1.2,label='CamSpec NPIPE (co-added, binned)',zorder=2)
        L=np.arange(len(Z[ref+'/'+k])); w=(L>=30)&(L<=(2500 if k=='tt' else 2000))
        for m,(c,s) in st.items(): ax.plot(L[w],100*sm(Z[m+'/'+k]*CAL[ref][k]/CAL[m][k]-Z[ref+'/'+k])[w]/sm(Z[ref+'/'+k])[w],color=c,ls=s,label=m.replace('_','').replace('x=1e-4','at the bound').replace('x=1','$c_2$ twice the bound').replace('c2','$c_2$'))
        ax.axhline(0,color=INK2,lw=1); ax.set_title(t,fontsize=10); ax.set_xlabel(r'$\ell$'); ax.set_ylabel(r'$\Delta D_\ell/D_\ell$ [%]'); ax.set_ylim((-2.5,2.5) if k=='tt' else (-6,6))
    ax=axs[1,0]; l=Z['lens_L']; p=Z[ref+'/lensbin']; n=len(p)
    for i,mk,lab in ((slice(0,10),'o','ACT DR6'),(slice(10,None),'s','Planck PR4')): ax.errorbar(l[i],100*(Z['lens_d']/p-1)[i],100*(Z['lens_err']/p)[i],fmt=mk,color=INK2,mfc=INK2 if mk=='o' else 'w',ms=5,lw=1.2,label=lab)
    L=np.arange(len(Z[ref+'/pp'])); w=(L>=10)&(L<=780)
    for m,(c,s) in st.items(): ax.plot(L[w],100*(Z[m+'/pp'][w]/Z[ref+'/pp'][w]-1),color=c,ls=s)
    ax.axhline(0,color=INK2,lw=1); ax.set_title('CMB lensing',fontsize=10); ax.set_xlabel(r'$L$'); ax.set_ylabel(r'$\Delta C_L^{\phi\phi}/C_L^{\phi\phi}$ [%]'); ax.set_ylim(-20,25); ax.legend(fontsize=8,loc='upper left')
    ax=axs[1,1]; z,o,v,e=Z['desi_z'],Z['desi_obs'],Z['desi_v'],Z['desi_err']; 
    for pre,mk,dx,lab in (('DM','o',-.012,r'$D_M/r_d$'),('DH','s',.012,r'$D_H/r_d$'),('DV','^',0,r'$D_V/r_d$')):
        i=np.array([x.startswith(pre) for x in o]); r=Z[ref+'/desi']; ax.errorbar(z[i]+dx,100*(v/r-1)[i],100*(e/r)[i],fmt=mk,color=INK2,mfc=INK2 if pre=='DM' else 'w',ms=5,lw=1.2,label=lab)
        if i.sum()>1:
            j=np.where(i)[0][np.argsort(z[i])]
            for m,(c,s) in st.items(): ax.plot(z[j]+dx,100*(Z[m+'/desi']/r-1)[j],color=c,ls=s,lw=1.6 if pre=='DM' else .9)
    ax.axhline(0,color=INK2,lw=1); ax.set_title(r'DESI DR2 BAO (thick lines $D_M$, thin lines $D_H$)',fontsize=10); ax.set_xlabel('$z$'); ax.set_ylabel('deviation [%]'); ax.legend(fontsize=8,ncol=3)
    h,lb=axs[0,0].get_legend_handles_labels(); f.legend(h,lb,loc='upper center',ncol=5,fontsize=9,bbox_to_anchor=(.5,.97)); f.text(.5,.02,r'All relative to the $\Lambda$CDM 0.06 eV best fit to CMB+DESI. TT and EE lines: each with its own best-fit calibration, smoothed over 51 multipoles; data minus the reference foregrounds.',ha='center',color=INK2,fontsize=9); save(f,'fig_residuals')
