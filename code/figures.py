"""All figures (PNG). Writes to ../papers/theory_final/figures. Needs scans.npz (scans.py), rev_cosmo.npz, rev_sn.npz, rev3_bounds.npz, and ../cosmology/final/final_numbers.json."""
import os,numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from data_fits import *; import katrin as T
H=os.path.dirname(os.path.abspath(__file__)); FIG=os.path.join(H,'..','papers','theory_final','figures')
BL,OR,AQ,INK,SEC,GR='#257de0','#f47230','#00b894','#191919','#666666','#d9d9d9'
plt.rcParams.update({'figure.dpi':150,'savefig.dpi':150,'font.size':10,'axes.edgecolor':'#999999','axes.labelcolor':INK,'xtick.color':SEC,'ytick.color':SEC,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False,
  'axes.grid':True,'grid.color':'#ececec','grid.linewidth':.8,'axes.axisbelow':True,'lines.linewidth':2,'legend.frameon':False,'axes.titlesize':10.5,'axes.titlelocation':'left','axes.titleweight':'bold'})
LNC,DMAX=np.log(1e10/125.),.059   # one cut-off, Lambda=1e10 GeV, everywhere
z=np.load(H+'/scans.npz'); xb=z['xb']; O=dict(zip(['s12','s13','s23','d21','d31'],xb)); M3=Model('3nu',**O); MA=Model('as',delta=1e-2,lnL=LNC,**O); NOOSC=Model('3nu',s12=0,s13=0,s23=0)
K3=dict(color=BL,lw=2.6,label='massive neutrinos'); KA=dict(color=OR,lw=1.6,ls=(0,(4,2.5)),label='zero-mass theory, $\\delta=0.01$')
def save(f,n): f.savefig(os.path.join(FIG,n),bbox_inches='tight',facecolor='white'); plt.close(f); print(n)
def rebin(a,k): n=len(a)//k*k; return a[:n].reshape(-1,k).sum(1)
def reactor():
    f,ax=plt.subplots(1,3,figsize=(15,4.3)); J,DB,K=JUNO(),DayaBay(),KamLAND()
    a=ax[0]; out={}
    for m,k in ((M3,K3),(MA,KA)):
        c,nu,R,B,mu=K.chi2(m,True); out[k['label']]=(c,R,B,nu)
        y=rebin(R/(1+nu[0]),2)/rebin(K.no,2); E=rebin(K.e,2)/2+.784; a.plot(180/E,y,**k)
    c,R,B,nu=out['massive neutrinos']; n=rebin(K.N,2); no=rebin(K.no*(1+nu[0]),2); ok=(rebin(K.e,2)/2<7.6); a.errorbar((180/E)[ok],((n-rebin(B,2))/no)[ok],(np.sqrt(n)/no)[ok],fmt='o',ms=4,color=INK,lw=1,label='KamLAND data, background subtracted')
    a.set(xlabel='$L_0/E_\\nu$ (km/MeV), $L_0=180$ km',ylabel='$\\bar\\nu_e$ survival probability',title='KamLAND (4th result, 2135 days)',ylim=(0,1.25),xlim=(20,100)); a.legend(fontsize=8.5,loc='upper right')
    a=ax[1]; P0=DB.Pbar(NOOSC); ec=(DB.lo+DB.hi)/2+.784; c,av,S=DB.chi2(M3,True); fl=1+av[:26]
    Lef=[.555,.603,1.587]
    for h,mk in ((0,'s'),(1,'^'),(2,'o')):
        N=(DB.O-DB.Bk)[:,h].sum(0); U=(DB.P/DB.ref)[:,h].sum(0)*fl*(1+av[26+4*h]); e=np.sqrt(DB.O[:,h].sum(0))/U
        a.errorbar(Lef[h]/ec*1e3/1e3,N/U,e,fmt=mk,ms=4.2,color=INK,mfc='white' if h<2 else INK,lw=1,label=['near hall EH1','near hall EH2','far hall EH3'][h])
        for m,k in ((M3,K3),(MA,KA)): a.plot(Lef[h]/ec,(DB.Pbar(m)*(DB.P/DB.ref))[:,h].sum(0)/(DB.P/DB.ref)[:,h].sum(0),**{**k,'label':None if h else k['label']})
    a.set(xlabel='$L_{\\rm eff}/E_\\nu$ (km/MeV)',ylabel='$\\bar\\nu_e$ survival probability',title='Daya Bay (3158 days)',ylim=(.868,1.012)); a.legend(fontsize=8.5,loc='lower right',ncol=2)
    a=ax[2]; c,av,S,B=J.chi2(M3,True); no=J.K@J.F.sum(0)*(1+av[9]); 
    g=lambda x:np.add.reduceat(x,np.arange(0,156,2)); y=g(J.N-B)/g(no); er=np.sqrt(np.maximum(g(J.N),1))/g(no); Ec=g(J.Ec)/2; ok=(Ec<8); a.errorbar(Ec[ok],y[ok],er[ok],fmt='o',ms=3,color=INK,lw=.8,label='JUNO data, background subtracted')
    for m,k in ((M3,K3),(MA,KA)): a.plot(J.Ec,J.signal(m)/(J.K@J.F.sum(0)),**k)
    a.set(xlabel='prompt energy (MeV)',ylabel='$\\bar\\nu_e$ survival probability',title='JUNO (207 days)',xlim=(1,8),ylim=(0,1.1)); a.legend(fontsize=8.5,loc='upper left')
    f.suptitle('Reactor antineutrinos, real data: the zero-mass theory and ordinary mass give the same curve',x=.07,ha='left',y=1.03,fontsize=12); save(f,'fig1_reactor.png')
def atmos():
    DC=DeepCore(); f,ax=plt.subplots(1,3,figsize=(15,4.3)); ec=np.sqrt(DC.eb[1:]*DC.eb[:-1]); cc=(DC.cb[1:]+DC.cb[:-1])/2; C,E=np.meshgrid(cc,ec,indexing='ij')
    c,a3,mu,b=DC.chi2(M3,True); a3=a3.copy(); un=DC.expect(DC.base(NOOSC),a3); L=np.where(C<0,-C*12742,20); x=np.log10(L/E).ravel(); edges=np.linspace(1.5,3.35,9); LE=np.r_[x,x]; pid=np.r_[np.zeros(64),np.ones(64)]
    mA=DC.expect(DC.base(MA),a3); dc2=DC.chi2(MA)-c
    for a,p,t in ((ax[0],1,'track-like events'),(ax[1],0,'cascade-like events')):
        ix=np.digitize(LE,edges); s=lambda q:np.array([q[(ix==i)&(pid==p)].sum() for i in range(1,len(edges))]); X=10**((edges[1:]+edges[:-1])/2); bg=a3[10]*DC.mu; d=s(un-bg)
        a.errorbar(X,s(DC.N-bg)/d,np.sqrt(s(DC.N))/d,fmt='o',ms=5,color=INK,lw=1.2,label='DeepCore data, 3 years'); a.plot(X,s(mu-bg)/d,**K3); a.plot(X,s(mA-bg)/d,**KA); a.set(xscale='log',xlabel='reconstructed $L/E$ (km/GeV)',ylabel='events / no-oscillation prediction',title=t,ylim=(.4,1.1)); a.legend(fontsize=8.5,loc='lower left')
    a=ax[2]; E=np.geomspace(100,3e4,500); lay=earth_layers(np.full(500,-1.)); pm=lambda m:np.abs(evolve_layers(m,E*1e9,lay)[:,1,1])**2
    a.plot(E/1e3,pm(M3),**K3); a.plot(E/1e3,pm(MA),**KA); a.plot(E/1e3,pm(Model('as',delta=DMAX,lnL=LNC,**O)),color=AQ,lw=1.8,ls='-.',label='zero-mass theory, $\\delta=0.059$ (limit)')
    class LV(Model):
        def H3(s,E,V=0.,anti=False): E=np.atleast_1d(E); h=np.zeros((len(E),3,3),complex); h[:,1,2]=h[:,2,1]=2.7e-28*E; return super().H3(E,V,anti)-h*1.
    a.plot(E/1e3,pm(LV('3nu',**O)),color=INK,lw=1,ls=':',label='mass + IceCube 90% limit operator'); a.set(xscale='log',xlabel='neutrino energy (TeV)',ylabel='$P(\\nu_\\mu\\to\\nu_\\mu)$, vertical path',title='TeV prediction (no data shown)',ylim=(.6,1.02)); a.legend(fontsize=8.5,loc='lower left')
    f.suptitle('Atmospheric neutrinos: identical at 6-56 GeV (real data), different above a few TeV',x=.07,ha='left',y=1.03,fontsize=12); save(f,'fig2_atmospheric.png'); print('DeepCore dchi2 at d=.01 (same osc. parameters)',dc2)
def lbl():
    f,ax=plt.subplots(2,2,figsize=(11,7)); 
    for i,(t,L,e,rho,o) in enumerate((('T2K, 295 km',295,(.15,2.),2.6,dict(s23=.561,d31=2.494e-3+7.4e-5,dcp=-1.97)),('NOvA, 810 km',810,(.6,5.),2.84,dict(s23=.57,d31=2.41e-3+7.4e-5,dcp=.82*np.pi)))):
        E=np.linspace(*e,900); q={**O,**o}; a1,a2=Model('3nu',**q),Model('as',delta=1e-2,lnL=LNC,**q)
        for j,(an,st) in enumerate(((False,''),(True,'\\bar'))):
            P,Q=[m.prob(E*1e9,L*KM,VCC_UNIT*rho*.5,an) for m in (a1,a2)]
            ax[0,i].plot(E,P[:,1,1],color=[BL,AQ][j],lw=2.4,label=('antineutrino' if j else 'neutrino')+', published best fit'); ax[0,i].plot(E,Q[:,1,1],color=INK,lw=1,ls=(0,(4,3)),label='zero-mass theory, $\\delta=0.01$' if j else None)
            ax[1,i].plot(E,P[:,0,1],color=[BL,AQ][j],lw=2.4); ax[1,i].plot(E,Q[:,0,1],color=INK,lw=1,ls=(0,(4,3)))
        ax[0,i].set(title=t,ylabel='$P(\\nu_\\mu\\to\\nu_\\mu)$',ylim=(0,1.05)); ax[1,i].set(xlabel='neutrino energy (GeV)',ylabel='$P(\\nu_\\mu\\to\\nu_e)$',ylim=(0,.12))
    ax[0,0].legend(fontsize=8,loc='lower right',bbox_to_anchor=(1.03,.02)); f.suptitle('Long-baseline probabilities at the published best-fit parameters (no event data are shown or fitted)',x=.07,ha='left',y=.96,fontsize=12); save(f,'fig3_long_baseline.png')
def solar():
    S=Solar(); E=np.geomspace(.1,15,60); f,a=plt.subplots(figsize=(8,4.8)); 
    a.plot(E,S.pee(M3,E),**K3); a.plot(E,S.pee(MA,E),**KA); a.plot(E,S.pee(Model('as',delta=1e-14,**O),E),color=AQ,lw=1.6,ls='-.',label='zero-mass theory, $\\delta=10^{-14}$ (excluded)')
    e=np.linspace(4,14,60); u=np.array([np.ones_like(e),e-10,(e-10)**2]); y=S.c0@u; s=np.sqrt(np.einsum('ie,ij,je->e',u,S.cov,u)); a.fill_between(e,y-s,y+s,color='#bbbbbb',alpha=.55,lw=0,label='SK + SNO $^8$B quadratic fit, 1$\\sigma$')
    for (n,x,p,s_),l in zip(S.bx,('pp','$^7$Be','pep')): a.errorbar(x,p,s_,fmt='o',ms=6,color=INK,lw=1.3,label='Borexino (Nature 2018)' if n=='pp' else None); a.annotate(l,(x,p),xytext=(6,8),textcoords='offset points',color=SEC)
    a.set(xscale='log',xlabel='neutrino energy (MeV)',ylabel='daytime $P_{ee}$ ($^8$B production profile)',ylim=(.1,.72),title='Solar neutrinos: the matter-effect upturn is the same as for massive neutrinos'); a.set_xticks([.1,.3,1,3,10],['0.1','0.3','1','3','10']); a.legend(fontsize=8.5,loc='lower left'); save(f,'fig4_solar.png')
def diff():
    f,ax=plt.subplots(1,2,figsize=(13,4.6),sharey=True); cf=[('reactor 1.7 km',(1.8,9),1.66,1.3,True,1e6),('reactor 52.5 km',(1.8,9),52.5,1.23,True,1e6),('reactor 180 km',(1.8,9),180,1.35,True,1e6),('T2K',(.2,3),295,1.3,False,1e9),('NOvA',(.8,5),810,1.42,False,1e9),('atmospheric',(1,3e4),12742,2.64,False,1e9)]
    for a,ln,t in ((ax[0],None,'without the loop term'),(ax[1],LNC,'with the loop term, cut-off $10^{10}$ GeV')):
        for d,c,l in ((5e-6,BL,'$\\delta=5\\times10^{-6}$'),(1e-2,OR,'$\\delta=0.01$')):
            for k,(n,r,L,V,an,u) in enumerate(cf):
                E=np.geomspace(*r,1500)*u; m=Model('as',delta=d,lnL=ln,**O); D=np.abs(m.prob(E,L*KM,VCC_UNIT*V,an)-M3.prob(E,L*KM,VCC_UNIT*V,an)).max((1,2)); q=D.reshape(-1,25).max(1); a.plot(E.reshape(-1,25).mean(1)/1e9,np.maximum(q,1e-16),color=c,lw=2,label=l if k==0 else None)
        a.axhline(3e-8,color=SEC,lw=1,ls=':'); a.set(xscale='log',yscale='log',xlabel='neutrino energy (GeV)',title=t,ylim=(1e-16,1)); a.legend(loc='upper left')
        for x,s in ((3.8e-3,'reactor'),(1.2,'T2K, NOvA'),(2e2,'atmospheric')): a.text(x,2e-16,s,ha='center',color=SEC,fontsize=8.5)
    ax[0].text(3,3e-13,'rounding error',fontsize=8,color=SEC); ax[0].text(1.5e-3,5e-8,'$3\\times10^{-8}$',fontsize=8,color=SEC); ax[0].set_ylabel('largest $|P_{\\rm theory}-P_{\\rm massive}|$, any channel'); f.suptitle('Difference between the zero-mass theory and ordinary mass',x=.07,ha='left',y=1.02,fontsize=12); save(f,'fig5_probability_difference.png')
def scan():
    f,ax=plt.subplots(1,2,figsize=(13,4.4)); a=ax[0]
    for x,y,c,l in ((z['lga'],z['sc0'],BL,'$\\mu_0^2=0$'),(z['lgb'],z['sc1'],OR,'$\\mu_0^2=0.1$ eV$^2$')): a.plot(x,y,color=c,marker='o',ms=4,label=l)
    a.axhline(3.84,color=SEC,lw=1,ls='--'); a.text(-7.6,4.3,'95% (one parameter)',color=SEC,fontsize=8.5); a.set(ylim=(-1,25),xlabel='$\\log_{10}\\delta$',ylabel='$\\chi^2-\\chi^2$(massive neutrinos)',title='Fit to all data sets, oscillation parameters refitted'); a.legend(loc='upper right')
    a=ax[1]; a.plot(z['lg2']+np.log10(39.1/LNC),z['sl'],color=AQ,marker='o',ms=4); a.axhline(3.84,color=SEC,lw=1,ls='--'); a.axvspan(0,1.2,color='#f2f2f2',lw=0); a.axvline(np.log10(DMAX),color=INK,lw=1,ls=':'); a.text(np.log10(DMAX)-.05,14,'published IceCube\nTeV limit',ha='right',fontsize=8.5,color=SEC); a.text(.05,22.5,'$\\delta>1$: not sensible',fontsize=8.5,color=SEC); a.set(ylim=(-1,25),xlim=(-3.2,1.2),xlabel='$\\log_{10}\\delta$',title='Same fit including the loop term'); save(f,'fig6_delta_scan.png')
def region():
    f,a=plt.subplots(figsize=(8.6,5.8)); d=np.geomspace(1e-16,1,600); m=np.geomspace(1e-4,10,500); D,Mu=np.meshgrid(d,m); d3,d2=O['d31'],O['d21']; mp=[np.sqrt(D/2*(Mu+x)) for x in (d3,d3-d2,0)]; Sm=sum(mp)
    osc=np.interp(np.log10(Mu+2.5e-3),np.log10(z['mus']+2.5e-3),z['lo']); w=np.abs(pmns(O['s12'],O['s13'],O['s23'],0)[0])**2; mb=2/(1+D)*sum(wi*q*q for wi,q in zip(w,mp))
    a.contourf(D,Mu,(np.log10(D)<osc)*1.,levels=[.5,2],colors=[BL],alpha=.30); a.contourf(D,Mu,(D>DMAX)*1.,levels=[.5,2],colors=[AQ],alpha=.35); a.contourf(D,Mu,(mb>.434)*1.,levels=[.5,2],colors=[INK],alpha=.28); ld=np.log10(D); lim=np.interp(ld,[-3,-2,np.log10(.03)],[24.3,25.4,27.5]); ok=(D>=1e-3)&(D<=.03)      # 95% limits on the mean m' (meV), cosmology paper, CMB+DESI
    mm=1e3*Sm/3; a.contourf(D,Mu,((mm>lim)&ok)*1.,levels=[.5,2],colors=[OR],alpha=.42); a.contourf(D,Mu,((mm>lim)&~ok)*1.,levels=[.5,2],colors=[OR],alpha=.16)
    a.contour(D,Mu,mm/lim,levels=[1.],colors=[OR],linewidths=1.6); a.contour(D,Mu,mm,levels=[19.4],colors=[SEC],linewidths=1.2,linestyles='dotted')
    a.axvspan(2e-9,1.6e-6,facecolor='#eeeeee',edgecolor='#bbbbbb',hatch='//',lw=0); a.text(6e-8,1.5e-2,'extra supernova-core cooling\n(estimate, not an exclusion)',rotation=90,ha='center',va='bottom',fontsize=9,color=INK,bbox=dict(fc='white',ec='none',alpha=.8,pad=1.5)); a.axvspan(1.8e-15,1.8e-10,ymin=0,ymax=.035,facecolor='none',edgecolor='#999999',hatch='....',lw=0); a.text(5.8e-13,1.65e-4,'early supernova $\\bar\\nu_e$ lost (estimate)',ha='center',fontsize=8.5,color=INK)
    a.text(1.5e-16,1e-3,'oscillation data\n(this fit)',fontsize=10); a.text(5.8e-2,6e-4,'IceCube\nTeV data',fontsize=8.5); a.text(.95,5,'KATRIN',fontsize=9,ha='right',color='white',weight='bold'); a.annotate('CMB+DESI fit: mean $m\'$\nabove 24-28 meV (95%)\npale: extrapolated',(5.5e-3,.6),xytext=(3e-6,.0065),fontsize=9,arrowprops=dict(arrowstyle='-',color=SEC,lw=.8)); a.text(3e-6,.28,'dotted: 19.4 meV,\nstrictest data set',fontsize=8.5,color=SEC)
    for n,x,y in (('A',1e-2,1e-4),('B',1e-2,.1)): a.plot(x,max(y,1.2e-4),'o',color=INK,ms=7,mec='white'); a.annotate(n+(' ($\\mu_0^2=0$)' if n=='A' else ''),(x,max(y,1.2e-4)),xytext=(-8,8),textcoords='offset points',ha='right')
    a.text(1.2e-12,1.6e-3,'open, but same as\nmassless neutrinos\nin kinematic tests',fontsize=9.5); a.text(3e-6,1.2e-3,'allowed',fontsize=10.5)
    a.set(xscale='log',yscale='log',xlabel='$\\delta$ (excess speed of $S$)',ylabel='common offset $\\mu_0^2$ (eV$^2$)',title='Parameter region of the zero-mass theory (colour = outside 90-95% limits)',xlim=(1e-16,1),ylim=(1e-4,10)); a.grid(False); save(f,'fig7_allowed_region.png')
def kat():
    f,ax=plt.subplots(1,3,figsize=(15,4.4),gridspec_kw=dict(wspace=.27)); e=np.linspace(-.05,.2,2001); mB=Model('as',delta=1e-2,mu02=.1,**O); w=np.abs(mB.U[0])**2; m0=.045; mm=np.array([m0**2,m0**2+O['d21'],m0**2+O['d31']])
    a=ax[0]; a.plot(e,np.where(e>0,e*e,0)*1e3,color=INK,lw=1.2,ls=':',label='massless, no new physics'); a.plot(e,T.dos_mass(e,mm,w)*1e3,**{**K3,'label':'ordinary mass, lightest 45 meV'}); a.plot(e,T.dos_as(e,mB.mp2,w,1e-2)*1e3,color=OR,lw=2,label='zero-mass theory B, pocket filled'); a.plot(e,T.dos_as(e,mB.mp2,w,1e-2,False)*1e3,color=AQ,lw=1.6,ls='--',label='zero-mass theory B, pocket empty')
    a.set(xlabel='energy below the endpoint, $E_0-K$ (eV)',ylabel='neutrino phase-space factor ($10^{-3}$ eV$^2$)',title='End of the spectrum',xlim=(-.05,.1),ylim=(0,8)); a.legend(fontsize=8.3,loc='upper left')
    U=T.Q-np.linspace(40,-5,91); r0=T.integ(T.dos_mass(T.EPS,[0],[1]),U); A=100/r0[0]; bg=.14; y0=A*r0+bg; ax2=ax[1]
    # refit norm, E0, bg so that only the shape difference remains
    def shape(rho):
        y=A*T.integ(rho,U)+bg; fn=lambda x:((1+x[0])*A*T.integ(np.where(T.EPS>0,T.EPS**2,0),U,x[1])+bg*(1+x[2])-y)/np.sqrt(y0); x,c,_=lm(fn,[0,0,0],[1e-3,5e-3,1e-2],it=20,tol=1e-15); return -fn(x)*np.sqrt(y0)/y0
    for rho,k in ((T.dos_mass(T.EPS,[.45**2]*3,w),dict(color=BL,lw=2.2,label='ordinary mass 0.45 eV (KATRIN limit)')),(T.dos_as(T.EPS,[.07]*3,w,1e-2),dict(color=OR,lw=2.2,label="zero mass, $m_\\beta^2=-0.14$ eV$^2$ (KATRIN centre)")),(T.dos_as(T.EPS,mB.mp2,w,1e-2),dict(color=AQ,lw=2,ls='--',label='zero mass, benchmark B'))): ax2.plot(U-T.Q,shape(rho)*100,**k)
    ax2.set(xlabel='retarding energy $U-E_0$ (eV)',ylabel='rate change vs massless (%)',title='Integrated rate, endpoint and norm refitted',xlim=(-40,5)); ax2.legend(fontsize=8.3,loc='lower left'); lo,hi=ax2.get_ylim(); ax2.set_ylim(lo*1.45,hi*1.1)
    a=ax[2]; rows=[('KATRIN 2025 (measured)',-.14,.15,.13,INK),('ordinary mass, inverted, minimum',2.45e-3,0,0,BL),('ordinary mass, normal, minimum',7.6e-5,0,0,BL),('zero-mass theory A',-2.4e-5,0,0,OR),('zero-mass theory B',-1.01e-3,0,0,OR)]
    for i,(n,v,l,h,c) in enumerate(rows[::-1]): a.errorbar(v,i,xerr=[[l],[h]] if l else None,fmt='o',color=c,ms=7,lw=2); a.text(-.30,i+.18,n,fontsize=9)
    a.axvspan(-1.6e-3,1.6e-3,color='#dddddd',lw=0); a.text(.006,4.45,'Project 8 goal\n(40 meV)$^2$',fontsize=8,color=SEC,va='top'); a.set(xlabel='$m_\\beta^2$ (eV$^2$)',title='Predictions against the measurement',yticks=[],xlim=(-.31,.06),ylim=(-.5,4.6)); f.suptitle('Tritium beta decay: the theory predicts $m_\\beta^2\\leq0$, far below present sensitivity',x=.07,ha='left',y=1.03,fontsize=12); save(f,'fig8_katrin.png')
def law():
    f,ax=plt.subplots(1,2,figsize=(13,4.3)); a=ax[0]; n=['JUNO','KamLAND','Daya Bay','DeepCore','all four together']; EN=z['EN']
    for i,(l,(v,s)) in enumerate(zip(n,EN)): a.errorbar(v,4-i,xerr=s,fmt='o',color=OR if i==4 else INK,ms=7,lw=2); a.text(.02,(4-i+.70)/5.2,f'{l}: {v:.4f} $\\pm$ {s:.4f}' if i==4 else f'{l}: {v:.3f} $\\pm$ {s:.3f}',transform=a.transAxes,fontsize=9)
    a.axvline(-1,color=BL,lw=1.5); r=1.35*np.max(np.abs(EN[:,0]+1)+EN[:,1]); a.set(yticks=[],xlim=(-1-2.2*r,-1+r),ylim=(-.5,4.7),xlabel='energy exponent $n$ of the phase, $L\\,E^n$',title='Measured exponent (mass or zero-mass theory: $-1$)')
    a=ax[1]; E=np.geomspace(1e-3,1e4,300); 
    for d,c,s in ((1e-2,OR,'--'),(DMAX,AQ,'-.')): el=V_HIGGS*np.sqrt(8*np.pi**2/(d*LNC))/1e9; a.plot(E,O['d31']*1e3*(1+(E/el)**2),color=c,ls=s,label=f'zero-mass theory, $\\delta={d:g}$')
    a.axhline(O['d31']*1e3,color=BL,lw=1.6,label='ordinary mass'); p=[('Daya Bay',.004,2.466+.075,.06),('T2K',.6,2.494+.074,.0545),('NOvA',2,2.41+.074,.07),('DeepCore 2023',25,2.41+.074,.07)]
    for i,(n_,x,y,s) in enumerate(p): a.errorbar(x,y,s,fmt='o',color=INK,ms=5,lw=1.4); a.annotate(n_,(x,y+s),xytext=(0,5),textcoords='offset points',ha='center',fontsize=8.5,color=SEC)
    a.set(xscale='log',xlabel='typical neutrino energy (GeV)',ylabel='effective $\\Delta m^2_{31}$ ($10^{-3}$ eV$^2$)',ylim=(2.2,3.4),title='Published $\\Delta m^2$ values and the TeV prediction'); a.legend(fontsize=8.5,loc='upper left'); save(f,'fig9_energy_law.png')
def tilt():
    t=np.load(H+'/rev3_bounds.npz'); f,a=plt.subplots(figsize=(8,4.6)); x=1+t['Z']      # from rev3_bounds.py
    for n,c,dy,tx in (('A',BL,-17,'$2.80\\times10^{-4}$'),('B',OR,13,'$2.47\\times10^{-3}$')):
        y=np.where(t[n]>0,t[n],np.nan); a.plot(x,y[:,0],color=c,label=f'benchmark {n}, khronon'); a.plot(x,y[:,1],color=c,lw=1.4,ls=(0,(4,2.5)),label=f'benchmark {n}, general vector with $c_1\\to0$')
        i=np.nanargmax(y[:,0]); a.plot(x[i],y[i,0],'o',color=c,ms=8,mec='white',mew=2); a.annotate(tx,(x[i],y[i,0]),xytext=(0,dy),textcoords='offset points',ha='center',color=SEC,fontsize=9)
    a.axhline(.095,color=INK,lw=1,ls='--'); a.text(1.2,.115,'upper limit on $c_2$ (cosmology, 1802.04303)',fontsize=8.5,color=SEC); a.axhline(2.5e-5,color=INK,lw=1,ls=':'); a.text(1.2,2.8e-5,'largest $c_2$ of region (ii) of 1802.04303',fontsize=8.5,color=SEC)
    a.set(xscale='log',yscale='log',xlabel='$1+z$',ylabel='smallest $c_2$ that stops the tilt',ylim=(1e-7,.4),xlim=(1,3e4),title='Relic neutrinos push the preferred frame; $c_2$ must hold it'); a.legend(loc='lower left',bbox_to_anchor=(0,.02),fontsize=8.8); save(f,'fig10_tilt.png')
def cosmo():
    import json; t=np.load(H+'/rev_cosmo.npz'); f,ax=plt.subplots(1,2,figsize=(13,4.5),gridspec_kw=dict(wspace=.52)); a=ax[0]; x=1/t['ag']
    for k,c,l,st in (('E',BL,'effective mass of the DESI analysis, $-0.068$ eV','-'),('B',OR,'zero-mass theory B','-'),('A',AQ,'zero-mass theory A','-')): a.plot(x,t[k],color=c,label=l,ls=st)
    a.axvline(1101,color=SEC,lw=1,ls=':'); a.text(1250,-.075,'CMB',color=SEC,fontsize=9); a.set(xscale='log',xlim=(1,2e4),ylim=(-.08,.02),xlabel='$1+z$',ylabel='energy shift per relic neutrino, summed (eV)',title='Same shift today, different history'); a.legend(fontsize=8.5,loc='upper left')
    a=ax[1]; D=json.load(open(H+'/../cosmology/final/final_numbers.json'))['main_table']['data']      # full fits of the cosmology paper
    R=(('ordinary mass 0.06 eV','m06'),('ordinary mass 0.06 eV + $c_2$','m06+c2'),('massless + $c_2$','c2'),('zero-mass theory A','A bound'),('zero-mass theory B','B'))
    for s,(n,c,m,dy) in enumerate((('CMB+DESI',INK,'o',.13),('P-ACT-L+DESI',BL,'D',-.13))):
        q=D[n]['chi2']; v=[q[k]['chi2']-q['massless']['chi2'] for _,k in R]; a.plot(v,[4-i+dy for i in range(5)],m,color=c,ms=8 if s==0 else 6.5,label=n)
        for i,u in enumerate(v): a.annotate(f'{u:+.1f}'.replace('-','\u2212'),(u,4-i+dy),xytext=(-31 if i==3 else 8,-3.5),textcoords='offset points',fontsize=8.5,color=SEC)
    a.axvline(0,color=INK,lw=1)
    a.set(yticks=range(5),yticklabels=[r[0] for r in R][::-1],ylim=(-.6,4.6),xlim=(-7,7.5),xlabel='$\\chi^2$ minus $\\chi^2$(massless neutrinos, GR);  left = better fit',title='Full fits to CMB and DESI data'); a.tick_params(axis='y',colors=INK); a.legend(fontsize=8.5,loc='lower right')
    save(f,'fig11_cosmology.png')
def sn():
    t=np.load(H+'/rev_sn.npz'); f,a=plt.subplots(figsize=(8,4.4)); a.plot(t['gr'],t['0p15s_e'],color=BL,label='0.15 s after bounce'); a.plot(t['gr'],t['6s_e'],color=OR,label='6 s after bounce'); a.axhline(.5,color=SEC,lw=1,ls='--'); a.set(xscale='log',xlabel='$\\delta$',ylabel='surviving fraction of $\\bar\\nu_e$ events',ylim=(0,1.08),xlim=(1e-15,1e-7),title='Supernova $\\bar\\nu_e$ outside the core: estimate with 1997 profiles'); a.legend(loc='center right',bbox_to_anchor=(.98,.3)); save(f,'fig12_supernova.png')
if __name__=='__main__':
    import sys; F=dict(reactor=reactor,atmos=atmos,lbl=lbl,solar=solar,diff=diff,scan=scan,region=region,kat=kat,law=law,tilt=tilt,cosmo=cosmo,sn=sn)
    for k in (sys.argv[1:] or F): F[k]()
