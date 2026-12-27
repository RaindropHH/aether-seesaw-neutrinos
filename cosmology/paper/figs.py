"""Figures of benchmark_b_fit.tex. All numbers from ../final/final_numbers.json (N) unless a line says otherwise. Sizes are true print sizes (text width 6.5 in)."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import os; os.environ['OMP_NUM_THREADS']='1'
import json,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator as Interp
R=CROOT; H=R+'/paper'
N=json.load(open(R+'/final/final_numbers.json')); P=json.load(open(R+'/fit_profiles/results.json'))['fits']
INK,G,LG='#191919','#666666','#e6e6e6'; BL,OR,AQ,VI='#257de0','#f47230','#00b894','#6a4ce2'
plt.rcParams.update({'font.size':8.5,'axes.edgecolor':'#9c9c9c','axes.labelcolor':INK,'text.color':INK,'xtick.color':G,'ytick.color':G,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':LG,'grid.linewidth':.6,'axes.axisbelow':True,'lines.linewidth':1.8,'legend.frameon':False,'legend.fontsize':8,'mathtext.fontset':'cm','font.family':'DejaVu Sans','pdf.fonttype':42,'axes.titlesize':8.5,'axes.titlelocation':'left'})
def save(f,n):
    f.savefig(R+'/../papers/benchmark_b_fit/figures/'+n+'.pdf',metadata={'CreationDate':None}); plt.close(f)
DASH=(0,(4,2.5))

# 1 relic energy density and required c2 (own evaluation; formulas as final/vecown.py)
def fig_stability():
    sys.path[:0]=[R+'/setup',R+'/validation']; import aefit
    K=8.617333262e-5; T0=(4/11)**(1/3)*2.7255*K*(3.044/3)**.25; og=2.4729793e-5; onu=og*7/8*(4/11)**(4/3)*3.044/3
    q=np.linspace(1e-4,45,20001); dq=q[1]-q[0]; f=1/(np.exp(q)+1); fp=-np.exp(q)*f*f; nrm=7*np.pi**4/120; d=.01
    def ev(mu,wb,wc,z):
        a=1/(1+z); r=p=W=I=0; g=lambda h:h.sum()*dq/nrm*onu
        for m in aefit.mprime(mu)/T0:
            Q=np.sqrt((d*q/2)**2+(a*m)**2); e=q+d*q/2-Q; v=1+d/2-d*d*q/4/Q; w=1-v*e/q
            r+=g(q*q*f*e); p+=g(q**3*f*v)/3; W+=-g(q**3*fp*e*w)/3; I+=-g(q**3*fp*q*w*w/v)/3
        den=(wb+wc)*a+4/3*og+r+p; c=lambda x:x/(1-1.5*x); return r/(3*onu),c(2/3*W/den),c(2/3*(W+I)/den)
    z=np.concatenate([[0],np.geomspace(.03,3000,260)]); fg,ax=plt.subplots(1,2,figsize=(6.5,2.75)); out={}
    for n,mu,c in (('B',.1,OR),('A',0.,AQ)):
        pr=[r for r in P if r['data']=='CMB+desi' and r['nl']=='hm15' and r['model']==n and r['coord']=='x=0.0001'][0]['params']
        y=np.array([ev(mu,pr['omega_b'],pr['omega_cdm'],t) for t in z]); x=1+z
        ax[0].plot(x,y[:,0],color=c); ax[1].plot(x,1e3*y[:,1],color=c); ax[1].plot(x,1e3*y[:,2],color=c,ls=DASH,lw=1.4)
        s=np.where(np.diff(np.sign(y[:,0])))[0]; out[n]=dict(khronon=y[:,1].max(),zk=z[y[:,1].argmax()],vector=y[:,2].max(),zv=z[y[:,2].argmax()],rho_zero=[float(z[i]-y[i,0]*(z[i+1]-z[i])/(y[i+1,0]-y[i,0])) for i in s],rho1100=float(np.interp(1100,z,y[:,0])),rho0=y[0,0])
    ax[0].axhline(0,color=G,lw=.8); ax[0].axhline(1,color=G,lw=.8,ls=DASH); ax[0].set_ylim(-2.2,1.35); ax[0].set_ylabel(r'$\rho_{\rm relic}\,/\,\rho_{\rm massless}$')
    ax[0].text(2000,1.06,'massless neutrinos',ha='right',va='bottom',color=G); ax[0].text(12,-1.1,'B'); ax[0].text(1.3,.35,'A'); ax[0].set_title('(a) energy density of the relics')
    ax[1].set_ylabel(r'required $c_2\ [10^{-3}]$'); ax[1].set_title('(b) smallest $c_2$ for stability at each $z$'); ax[1].set_ylim(0,4.6)
    ax[1].text(230,2.12,'B'); ax[1].text(3,3.56,'B'); ax[1].text(2.2,.44,'A'); ax[1].plot([],[],color=G,label='khronon (used here)'); ax[1].plot([],[],color=G,ls=DASH,lw=1.4,label=r'aether vector, $c_1\to0$'); ax[1].legend(loc='upper right')
    for a in ax: a.set_xscale('log'); a.set_xlabel('$1+z$'); a.set_xlim(1,3000)
    fg.tight_layout(); save(fg,'fig1_relics_stability'); print('fig1',json.dumps(out,indent=1))

# 2 residuals (spectra from fit_profiles/residuals.npz)
def fig_residuals():
    Z=np.load(R+'/fit_profiles/residuals.npz'); ms=list(Z['models']); ref=ms[0]
    jb={'LCDM .06 eV':('m06',''),'GR massless':('massless',''),'massless + c2 (best)':('c2','free'),'B, x=1e-4':('B','x=0.0001'),'B, x=1':('B','x=1')}
    CAL={}
    for m,(a,c) in jb.items():
        q=[r for r in P if r['data']=='CMB+desi' and r['nl']=='hm15' and r['model']==a and r['coord']==c][0]['nuis']; CAL[m]={'tt':q['A_planck']**2,'ee':q['A_planck']**2*q['calEE']}
    st={ms[1]:(VI,'-','massless, GR'),ms[2]:(BL,'-','massless + best $c_2$'),ms[3]:(OR,'-','B, $c_2$ at the bound'),ms[4]:(OR,DASH,'B, $c_2$ twice the bound')}
    f,axs=plt.subplots(2,2,figsize=(6.5,4.7)); sm=lambda y:np.convolve(np.pad(y,25,'edge'),np.ones(51)/51,'valid')
    for ax,k,t in ((axs[0,0],'tt','(a) temperature, TT'),(axs[0,1],'ee','(b) E polarisation, EE')):
        l,d,e=Z['d_'+k]; D=np.interp(l,np.arange(4001),sm(Z[ref+'/'+k])); ax.errorbar(l,100*d/D,100*e/D,fmt='o',color=G,ms=2.6,lw=.8,zorder=2); L=np.arange(4001); w=(L>=30)&(L<=(2500 if k=='tt' else 2000))
        for m,(c,s,_) in st.items(): ax.plot(L[w],100*sm(Z[m+'/'+k]*CAL[ref][k]/CAL[m][k]-Z[ref+'/'+k])[w]/sm(Z[ref+'/'+k])[w],color=c,ls=s,lw=1.4,zorder=3)
        ax.axhline(0,color=INK,lw=.8); ax.set_title(t); ax.set_xlabel(r'multipole $\ell$'); ax.set_ylabel(r'$\Delta D_\ell/D_\ell$ [%]'); ax.set_ylim((-2.5,2.5) if k=='tt' else (-6,6)); ax.xaxis.set_major_locator(plt.MultipleLocator(500))
    ax=axs[1,0]; l=Z['lens_L']; p=Z[ref+'/lensbin']; hs=[]
    for i,mk,lab in ((slice(0,10),'o','ACT DR6'),(slice(10,None),'s','Planck PR4')): hs.append(ax.errorbar(l[i],100*(Z['lens_d']/p-1)[i],100*(Z['lens_err']/p)[i],fmt=mk,color=G,mfc=G if mk=='o' else 'w',ms=3.4,lw=.8,label=lab))
    L=np.arange(4001); w=(L>=10)&(L<=780)
    for m,(c,s,_) in st.items(): ax.plot(L[w],100*(Z[m+'/pp'][w]/Z[ref+'/pp'][w]-1),color=c,ls=s,lw=1.4,zorder=3)
    ax.axhline(0,color=INK,lw=.8); ax.set_title('(c) CMB lensing'); ax.set_xlabel(r'multipole $L$'); ax.set_ylabel(r'$\Delta C_L^{\phi\phi}/C_L^{\phi\phi}$ [%]'); ax.set_ylim(-20,54); ax.legend(loc='upper left',ncol=2,handletextpad=.2,columnspacing=1)
    ax=axs[1,1]; z,o,v,e=Z['desi_z'],Z['desi_obs'],Z['desi_v'],Z['desi_err']; r=Z[ref+'/desi']
    for pre,mk,dx,lab in (('DM','o',-.012,r'$D_M$'),('DH','s',.012,r'$D_H$'),('DV','^',0,r'$D_V$')):
        i=np.array([x.startswith(pre) for x in o]); ax.errorbar(z[i]+dx,100*(v/r-1)[i],100*(e/r)[i],fmt=mk,color=G,mfc=G if pre=='DM' else 'w',ms=3.4,lw=.8,label=lab)
        if i.sum()>1:
            j=np.where(i)[0][np.argsort(z[i])]
            for m,(c,s,_) in st.items(): ax.plot(z[j]+dx,100*(Z[m+'/desi']/r-1)[j],color=c,ls=s,lw=1.5 if pre=='DM' else .7,zorder=3)
    ax.axhline(0,color=INK,lw=.8); ax.set_title('(d) DESI distances'); ax.set_xlabel('redshift $z$'); ax.set_ylabel('deviation [%]'); ax.set_ylim(-5.4,5.8); ax.legend(ncol=3,loc='upper right',handletextpad=.2,columnspacing=1)
    h=[plt.Line2D([],[],color=c,ls=s,lw=1.6) for c,s,_ in st.values()]; f.tight_layout(rect=(0,0,1,.95)); f.legend(h,[x[2] for x in st.values()],loc='upper center',ncol=4,fontsize=8,columnspacing=1.4,handlelength=1.8); save(f,'fig2_residuals')

# 3 c2 profiles
def fig_c2():
    f,axs=plt.subplots(1,2,figsize=(6.5,3.0),sharey=True)
    for ax,d,t,key in ((axs[0],'CMB+desi','(a) CMB+DESI','CMB+DESI'),(axs[1],'P-ACT-L+desi','(b) P-ACT-L+DESI','P-ACT-L+DESI')):
        T=N['main_table']['data'][key]['chi2']; r0=T['massless']['chi2']
        def pts(m,extra=()):
            o=sorted([(r['c2'],r['chi2']-r0) for r in P if r['data']==d and r['nl']=='hm15' and r['model']==m and not r['coord'].startswith('start')]+list(extra)); u=[]
            for c,x in o:
                if u and abs(c-u[-1][0])<.012*max(c,1e-3): u[-1]=min(u[-1],(c,x),key=lambda s:s[1])
                else: u.append((c,x))
            return np.array(u)
        ex=lambda m:[(T[m]['c2'],T[m]['chi2']-r0)]
        c2=pts('c2',ex('c2')+[(0,0)]); B=pts('B'); A=pts('A',ex('A bound')+ex('A free')); m6=pts('m06+c2',ex('m06+c2')+[(0,T['m06']['chi2']-r0)])
        ax.axvspan(0,B[0,0]*1e3,color=OR,alpha=.10,lw=0); ax.axhline(0,color=G,lw=.8)
        def cv(u,c,mk,ls='-',z=3):
            x=u[:,0]*1e3
            if len(x)>3: g=np.linspace(x[0],x[-1],300); ax.plot(g,Interp(x,u[:,1])(g),color=c,ls=ls,lw=1.6,zorder=z)
            ax.plot(x,u[:,1],mk,color=c,ms=4,mec='w',mew=.5,zorder=z+1)
        cv(m6,INK,'^',DASH,2); ax.plot(m6[:,0]*1e3,m6[:,1],'^',color=INK,ms=5.5,mec='w',mew=.5,zorder=7,clip_on=False); cv(c2,BL,'o'); cv(A,AQ,'s')
        x=B[:,0]*1e3; g=np.linspace(x[0],x[-1],200); ax.plot(g,Interp(x,B[:,1])(g),color=OR,lw=1.6,zorder=5); ax.plot(x,B[:,1],'D',color=OR,ms=4.2,mec='w',mew=.5,zorder=6)
        ax.set_xlim(0,7.6); ax.set_ylim(-7,12); ax.set_title(t); ax.set_xlabel(r'$c_2\ [10^{-3}]$'); ax.text(1.24,11.4,'B unstable',ha='center',va='top',color=G); print(key,len(c2),len(B),len(A),m6)
    axs[0].set_ylabel(r'$\chi^2-\chi^2$(massless, GR)')
    h=[plt.Line2D([],[],color=c,ls=l,marker=m,ms=4,lw=1.6,mec='w',mew=.5) for c,l,m in ((OR,'-','D'),(BL,'-','o'),(INK,DASH,'^'),(AQ,'-','s'))]; h[2].set_markersize(6)
    f.tight_layout(rect=(0,0,1,.93)); f.legend(h,['benchmark B','massless + $c_2$','0.06 eV + $c_2$','benchmark A'],loc='upper center',ncol=4,columnspacing=1.8); save(f,'fig3_c2_profiles')

# 4 all likelihood choices
def fig_choices():
    V={**N['likelihood_variants']['data'],'cam-ee18-act+desi':N['main_table']['data']['CMB+DESI'],'pact-sr2-act+desi':N['main_table']['data']['P-ACT-L+DESI']}; hl=(('cam','CamSpec'),('plik','Plik-lite'),('pact','P-ACT')); ee=(('ee18','2018 EE'),('sr2','SRoll2 EE')); le=(('nolens','no lensing'),('pr3','PR3 lensing'),('pr4','PR4 lensing'),('act','ACT lensing'))
    f,ax=plt.subplots(figsize=(6.5,4.3)); y=0; yt=[];yl=[]
    for h,hn in hl:
        top=y
        for e,en in ee:
            for l,ln in le:
                k='%s-%s-%s+desi'%(h,e,l)
                if k not in V: continue
                q=V[k]['differences']; v=[(q['B-m06'],G,'^'),(q['B-massless'],VI,'o'),(q['B-c2'],BL,'s')]; ax.plot([v[0][0],v[2][0]],[-y,-y],color=LG,lw=1,zorder=1)
                for x,c,m in v: ax.plot(x,-y,m,color=c,ms=5.4,mec='w',mew=.6,zorder=3)
                yt.append(-y); yl.append(hn+', '+en+', '+ln+(' *' if k in('cam-ee18-act+desi','pact-sr2-act+desi') else '')); y+=1
        y+=.8
    ax.axvline(0,color=INK,lw=1); ax.axvspan(-.5,.5,color='#999999',alpha=.18,lw=0); ax.set_yticks(yt); ax.set_yticklabels(yl,fontsize=7.5,color=INK); ax.grid(axis='y',visible=False); ax.set_xlim(-11.5,7); ax.set_ylim(-y+.3,.8)
    ax.set_xlabel(r'$\chi^2$(B) $-$ $\chi^2$(comparison model), with DESI in every row'); ax.text(-.7,-y+.45,'B fits better',ha='right',va='bottom',color=G); ax.text(.7,-y+.45,'B fits worse',ha='left',va='bottom',color=G)
    h=[plt.Line2D([],[],color=c,marker=m,ls='',ms=5.4) for c,m in ((G,'^'),(VI,'o'),(BL,'s'))]; f.tight_layout(rect=(0,0,1,.95)); f.legend(h,['against 0.06 eV','against massless, GR','against massless + $c_2$'],loc='upper center',ncol=3); f.subplots_adjust(left=.33); save(f,'fig4_likelihood_choices'); print('choices',len(yt))

# 5 m' profiles
def fig_mprime():
    M=N['mprime_and_mu0sq_profiles']; f,axs=plt.subplots(1,2,figsize=(6.5,2.95),sharey=True)
    def cv(ax,k,c,ls,mk,lab):
        p=sorted((x['mbar_eV']*1e3,x['chi2-min']) for x in M[k]['points']); u=[]
        for a in p:
            if u and abs(a[0]-u[-1][0])<.2: continue
            u.append(a)
        u=np.array(u); g=np.linspace(u[0,0],u[-1,0],400); ax.plot(g,Interp(*u.T)(g),color=c,ls=ls,lw=1.6,label=lab); ax.plot(*u.T,mk,color=c,ms=4,mec='w',mew=.5,zorder=4)
    cv(axs[0],'CMB+DESI',BL,'-','o','CMB+DESI'); cv(axs[0],'P-ACT-L+DESI',VI,'-','D','P-ACT-L+DESI'); cv(axs[0],'CMB+DESI, SRoll2 EE + PR4 lensing',AQ,'-','s','CMB+DESI, SRoll2 EE\n+ PR4 lensing')
    cv(axs[1],'CMB+DESI delta=.001','#7db4f0','-','D',r'$\delta=0.001$'); cv(axs[1],'CMB+DESI',BL,'-','o',r'$\delta=0.01$'); cv(axs[1],'CMB+DESI delta=.03','#1a56a0','-','s',r'$\delta=0.03$'); cv(axs[1],'CMB+DESI delta=.059','#0b2447','-','^',r'$\delta=0.059$')
    for ax in axs: ax.axhline(2.71,color=G,lw=1,ls=DASH); ax.axvline(22.54,color=G,lw=1); ax.set_xlim(0,33); ax.set_ylim(-.3,8.5); ax.set_xlabel(r"mean $m'$ of the three channels [meV]"); ax.legend(loc='upper left',bbox_to_anchor=(0,1.02)); ax.text(22.9,8.3,'B',va='top'); ax.text(.6,2.8,'95%, one-sided',color=G,va='bottom')
    axs[0].set_ylabel(r'$\chi^2-\chi^2_{\rm min}$ of the family'); axs[0].set_title(r'(a) $\delta=0.01$, three data sets'); axs[1].set_title(r'(b) CMB+DESI, four values of $\delta$'); f.tight_layout(); save(f,'fig5_mprime_profiles')

# 6 published limit (intervals from fit_posteriors/results.json, the source of the final file; row None: ../review_response/published_limit/post, public EFTCAMB code, logarithmic prior only)
def fig_published():
    Q=json.load(open(R+'/fit_posteriors/results.json'))['posteriors']; E=[10**json.load(open(R+'/../review_response/published_limit/post/massless_%s_BKP+lens+DES+Pth_hor_desfull.json'%w))['lc2_95'] for w in ('early','late')]
    rows=[('P18','Planck 2018'),('P18+pr3lens','+ PR3 lensing'),('P18+pr3lens+oldbao','+ PR3 lensing + older BAO'),('P18+pr3lens+pantheon+desy1','+ PR3 lensing + DES Y1$^*$\n+ Pantheon'),(None,'same + BICEP2/Keck, full DES Y1\n(EFTCAMB)'),('P18+pr3lens+desi','+ PR3 lensing + DESI'),('CMB+desi','CMB+DESI (this paper)')]
    f,ax=plt.subplots(1,2,figsize=(6.5,3.6),sharey=True,gridspec_kw=dict(width_ratios=[1.1,1])); print('EFTCAMB early, late',E)
    for i,(k,l) in enumerate(rows):
        if k is None:
            for x,c,dy in zip(E,(BL,OR),(.15,-.15)): ax[1].plot(1e3*x,-i+dy,'D',ms=5,color=c,mfc='w',mew=1.4)
            ax[0].text(5,-i,'logarithmic prior only',ha='center',va='center',color=G,fontsize=8); ax[1].text(2.25,-i,'EFTCAMB',ha='center',va='center',color=G,fontsize=8); continue
        for s,c,dy in (('',BL,.15),('|late',OR,-.15)):
            q=Q[k+'|massless'+s]; w=q['flat']['c2']; ax[0].plot([1e3*w['lo95'],1e3*w['hi95']],[-i+dy]*2,color=c,lw=1); ax[0].plot([1e3*w['lo68'],1e3*w['hi68']],[-i+dy]*2,color=c,lw=3,solid_capstyle='round'); ax[0].plot(1e3*w['med'],-i+dy,'o',ms=4.6,color=c,mec='w',mew=.7); ax[1].plot(1e3*q['log']['1e-13']['up95'],-i+dy,'<',ms=6,color=c)
    ax[1].axvline(.63,color=INK,lw=1,ls=DASH); ax[1].text(.6,1.25,'published',ha='right',va='center',color=G,fontsize=8); ax[0].set_yticks([-i for i in range(len(rows))]); ax[0].set_yticklabels([l for _,l in rows],color=INK,fontsize=8); ax[0].set_ylim(-len(rows)+.5,1.5); ax[0].set_xlabel(r'$c_2\ [10^{-3}]$, prior flat in $c_2$'); ax[1].set_xscale('log'); ax[1].set_xlim(.2,10); ax[1].set_xticks([.3,1,3,10]); ax[1].set_xticklabels(['0.3','1','3','10']); ax[1].xaxis.set_minor_formatter(plt.NullFormatter()); ax[1].set_xlabel(r'95% upper limit on $c_2\ [10^{-3}]$,'+'\n'+r'prior flat in $\log_{10}c_2$ from $10^{-13}$')
    for a in ax: a.grid(axis='y',visible=False)
    h=[plt.Line2D([],[],color=c,lw=3) for c in (BL,OR)]; f.tight_layout(rect=(0,0,1,.93)); f.legend(h,['perturbations evolved from early times','switched on only at scale factor $a=0.01$'],loc='upper center',ncol=2); save(f,'fig6_published_limit')

# 7 smallest c1 (fit_external/out/a5_wkb.json)
def fig_c1():
    W=json.load(open(R+'/fit_external/out/a5_wkb.json')); s=N['stability']; kb,vb=s['khronon bound c2>'],s['Einstein-aether vector bound for c1->0, c2>']; f,ax=plt.subplots(1,2,figsize=(6.5,2.7),sharey=True)
    for a,b,t in ((ax[0],'B','(a) benchmark B'),(ax[1],'A','(b) benchmark A')):
        d=sorted((float(k.split()[1]),v) for k,v in W.items() if k[0]==b); x=np.array([q[0] for q in d])*1e3
        for key,c,m,l in (('c1_N1',BL,'o','growth below $e$'),('c1_N7',OR,'s','growth below $e^7$')): y=np.array([q[1][key][0] for q in d]); k=y>1.5e-10; a.semilogy(x[k],y[k],'-',color=c,marker=m,ms=4,mec='w',mew=.5,lw=1.6,label=l)
        a.axhline(2e-7,color=G,lw=1); lo,hi=kb[b]*1e3,vb[b]*1e3; a.axvline(lo,color=G,lw=1); a.axvline(hi,color=G,lw=1,ls=DASH); a.set_xlim(lo-.07*(hi-lo),hi+.09*(hi-lo)); a.set_ylim(1e-10,1e-2); a.set_title(t); a.set_xlabel(r'$c_2\ [10^{-3}]$'); a.text(hi-.02*(hi-lo),3e-3,r'$c_1\to0$ bound',ha='right',va='center',color=G,fontsize=8)
        if b=='B': a.text(lo+.02*(hi-lo),1.4e-7,'$c_1=c_{14}=2\\times10^{-7}$',ha='left',va='top',color=G,fontsize=8); a.text(lo+.02*(hi-lo),3e-3,'khronon bound',ha='left',va='center',color=G,fontsize=8)
    ax[0].set_ylabel('smallest allowed $c_1$'); ax[0].legend(loc='lower left',bbox_to_anchor=(.06,0)); f.tight_layout(); save(f,'fig7_vector_modes')

# 8 S8
def fig_s8():
    S=N['weak_lensing_S8']; pub=S['published S8 (mean,+,-)']; f,ax=plt.subplots(figsize=(6.5,3.0)); y=0; yt=[];yl=[]
    nm={'KiDS-Legacy 2503.19441':'KiDS-Legacy, shear','DES Y6 shear NLA 2602.10065':'DES Y6, shear (alignment model NLA)','DES Y6 shear TATT 2602.10065':'DES Y6, shear (alignment model TATT)','DES Y6 3x2pt 2601.14559':r'DES Y6, 3$\times$2pt','HSC Y3+DESI n(z) 2511.18134v5':'HSC Y3 shear, DESI redshifts'}
    for k,(m,u,l) in pub.items(): ax.errorbar(m,-y,xerr=[[l],[u]],fmt='o',color=INK,ms=4.6,lw=1.4); yt.append(-y); yl.append(nm[k]); y+=1
    y+=.5
    for k,l,c in (('m06__c2=0',r'$0.06$ eV',G),('massless__c2=0','massless, GR',VI),('m06__c2free',r'$0.06$ eV + $c_2$',INK),('massless__c2free','massless + $c_2$',BL),('B__c2crit','B, $c_2$ at the bound',OR)):
        for d,mk,dy in (('CMB+desi','o',.17),('P-ACT-L+desi','s',-.17)): m,s=S['data'][d][k]['S8']; ax.errorbar(m,-y+dy,xerr=s,fmt=mk,color=c,ms=4.4,lw=1.3,mfc=c if mk=='o' else 'w')
        yt.append(-y); yl.append(l); y+=1
    ax.set_yticks(yt); ax.set_yticklabels(yl,color=INK,fontsize=8); ax.axhline(-4.75,color='#9c9c9c',lw=.8); ax.grid(axis='y',visible=False); ax.set_ylim(-y+.4,.6); ax.set_xlabel(r'$S_8$ (mean and 68% range)'); ax.text(.8555,-2,'measured by weak-lensing\nsurveys, assuming GR',ha='right',va='center',color=G); ax.set_xlim(.762,.857)
    h=[plt.Line2D([],[],color=G,marker='o',ls='',ms=4.4),plt.Line2D([],[],color=G,marker='s',ls='',ms=4.4,mfc='w')]; ax.legend(h,['predicted from CMB+DESI','predicted from P-ACT-L+DESI'],loc='lower left',bbox_to_anchor=(0,.0),fontsize=8); f.tight_layout(); save(f,'fig8_S8')
if __name__=='__main__':
    for g in (fig_stability,fig_residuals,fig_c2,fig_choices,fig_mprime,fig_published,fig_c1,fig_s8): g()
