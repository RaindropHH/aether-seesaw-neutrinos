from common import *
import os,pickle,sympy as sp, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
INK,SEC='#191919','#666666'; BL,OR,AQ='#257de0','#f47230','#00b894'; OUT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','papers','gravity_leakage','figures','')
plt.rcParams.update({'font.size':11,'axes.edgecolor':'#bbbbbb','axes.labelcolor':INK,'text.color':INK,'xtick.color':SEC,'ytick.color':SEC,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':12,'axes.titlelocation':'left','savefig.dpi':190,'axes.axisbelow':True})
REF=dict(color=SEC,lw=1.5,ls=(0,(6,4)))
C2={n:c2req(d,m) for n,(d,m,_) in BM.items()}; which=sys.argv[1:] or list('12345')
TIT={'A':'Benchmark A','B':'Benchmark B'}
def save(f,n): f.savefig(OUT+n,bbox_inches='tight',facecolor='white'); plt.close(f)
if '1' in which:   # integrands: hand formula against the two codes
    G=os.path.dirname(os.path.abspath(__file__))+'/..'; sys.path.insert(0,G+'/calc_covariant'); cwd=os.getcwd(); os.chdir(G+'/calc_covariant'); import integrand as ic; os.chdir(cwd)
    c14,c2=sp.Rational(2,10**7),sp.Rational(28,10**5); c1=sp.Rational(3,10**7); s=float(s0(2.8e-4,2e-7)); pref=2*2e-7/(2-2e-7)
    ys=[sp.Rational(1,10),sp.Rational(3,10),sp.Rational(7,10),sp.Rational(3,2),3,8,20,60,200]
    dd=ic.diffs({ic.c1:c1,ic.c2:c2,ic.c3:-c1,ic.c4:c14-c1,ic.g0:sp.Rational(3,2),ic.g1:sp.Rational(7,5),ic.be:sp.Rational(3,4)},('v2',))
    ev=lambda e,y,g:float(sp.re(sp.nsimplify(sp.sympify(e).subs(ic.w,sp.I*y)))-g*(3*sp.sympify(y)**2-1)/(1+sp.sympify(y)**2)**2)   # exact rationals, Einstein part subtracted
    covVF=[ev(-dd['f','v2'][0],y,sp.Rational(5,6)) for y in ys]; covSF=[ev(dd['H','v2'][0]-dd['f','v2'][0],y,sp.Rational(1,6)) for y in ys]
    ae=pickle.load(open(G+'/calc_physical/aether.pkl','rb')); sy={q.name:q for e in ae.values() for q in e.free_symbols}
    ph={k:[float(ae[k].subs({sy['y']:y,sy['c14']:c14,sy['c2']:c2,sy['xi']:0}))/2 for y in ys] for k in ae}
    Y=np.geomspace(.05,400,600); pp=pref*s*s/(s*s+Y*Y); h={'VF':pp/3/(1+Y*Y)**2,'SF':pp*(3*Y**6+Y**4-5*Y**2-3)/(6*(1+Y*Y)**3)}; yf=np.array([float(q) for q in ys])
    f,ax=plt.subplots(1,2,figsize=(12,4.6))
    for a,k,cv,t in ((ax[0],'VF',covVF,'Photon minus fermion'),(ax[1],'SF',covSF,'Higgs ($\\xi=0$) minus fermion')):
        a.plot(Y,h[k]/2e-7,color=BL,lw=2); a.plot(yf,np.array(cv)/2e-7,'o',color=OR,ms=9,mec='white',mew=1.5); a.plot(yf,np.array(ph[k])/2e-7,'x',color=INK,ms=7,mew=1.6)
        a.set(xscale='log',title=t,xlabel='$y$ = loop frequency / wave number'); a.axhline(0,color='#d9d9d9',lw=1); a.axvline(s,**REF); a.text(s*1.12,a.get_ylim()[1]*.93,'spin-0 speed $s_0=37$',fontsize=9.5,color=SEC,va='top')
        print(k,'max relative difference: covariant',np.max(abs(np.array(cv)/np.interp(yf,Y,h[k])-1)),'physical against covariant',np.max(abs(np.array(ph[k])/np.array(cv)-1)))
    ax[0].set_ylabel('aether part of the integrand $/\\,c_{14}$')
    f.legend(handles=[Line2D([],[],color=BL,lw=2,label='hand derivation (this paper)'),Line2D([],[],color=OR,marker='o',ls='',ms=9,mec='white',label='method 1: covariant, 13$\\times$13 propagator'),Line2D([],[],color=INK,marker='x',ls='',ms=7,mew=1.6,label='method 2: physical modes')],loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,-.07)); f.tight_layout(); save(f,'fig1_integrand.png')
CASE=[('sym',None,BL,'o','(i) Lorentz-symmetric cut-off'),('k',None,OR,'s','(ii) wave-number cut-off, Einstein part subtracted'),('eta',None,AQ,'D','(iii) cut-off tilted by $\\eta=c_2$ (reference case)'),('full',None,INK,'X','(iv) wave-number cut-off on everything')]
if '2' in which:
    rows=[('flav','neutrino flavour\n(recast by me)'),('egam','photon against electron\n(published)'),('nue','neutrino against electron\n(published, one event)'),('c13','speed of gravitational waves\n(published)'),('ksc','strong coupling\n(theory breaks down)')]
    f,ax=plt.subplots(1,2,figsize=(12.5,5.6),sharey=True)
    for a,(n,(d,mu,NS)) in zip(ax,BM.items()):
        cc=crit(d); a.axvline(1e11,**REF)
        for i,(k,_) in enumerate(rows):
            for q,(cs,e,co,mk,_) in enumerate(CASE):
                if k=='ksc' and q: continue
                v=lims(cs,C2[n],d,cc,NS=NS)[k]; y=-i+(.27-.18*q if k!='ksc' else 0); a.plot([1e7,v],[y,y],color='#dddddd',lw=1.2,zorder=1); a.plot(v,y,mk,color=co if k!='ksc' else '#ffffff',mec='white' if k!='ksc' else INK,ms=9,mew=1.4,zorder=3)
        a.set(xscale='log',xlim=(3e7,1e14),ylim=(-4.75,.6),xlabel='largest natural cut-off $\\Lambda$ (GeV)'); a.set_title(TIT[n]+f': $\\delta=0.01$, $\\mu_0^2={mu:g}$ eV$^2$, $c_2='+{'A':'2.8\\times10^{-4}$','B':'2.4\\times10^{-3}$'}[n])
        a.set_yticks([-i for i in range(5)],[r[1] for r in rows]); a.tick_params(axis='y',length=0,labelcolor=INK); a.text(8.5e10,-4.62,'$10^{11}$ GeV, used in\nthe earlier paper',fontsize=9,color=SEC,ha='right',va='bottom')
    f.legend(handles=[Line2D([],[],color=c,marker=m,ls='',ms=9,mec='white',label=l) for _,_,c,m,l in CASE],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.55,-.1)); f.tight_layout(); save(f,'fig2_limits.png')
if '3' in which:
    f,ax=plt.subplots(1,2,figsize=(12.5,4.9),sharey=True); E_=np.geomspace(1e-9,1,90)
    for a,(n,(d,mu,NS)) in zip(ax,BM.items()):
        cc=crit(d); s=s0(C2[n],2e-7); fl,eg=[],[]
        for e in E_:
            u,v,_=coef2('eta',C2[n],2e-7,eta=e); fl.append(top(lambda L:abs(lowE(L,u,v)[0]),cc)); eg.append(top(lambda L:abs(lowE(L,u,v)[1]),C6))
        kk=float(ksc(C2[n],2e-7,2e-7))/3; a.axhline(kk,**REF); a.text(.8,kk*1.2,'strong coupling / 3',fontsize=9.5,color=SEC,ha='right'); a.axhline(1e11,**REF); a.text(1.3e-9,7.5e10,'$10^{11}$ GeV, used in the earlier paper',fontsize=9.5,color=SEC,va='top')
        a.plot(E_,fl,color=BL,lw=2); a.plot(E_,eg,color=OR,lw=2)
        for x,l in ((C2[n],'$\\eta=c_2$'),(.01,'$\\eta=\\delta$')): a.axvline(x,color='#cccccc',lw=1,zorder=0); a.text(x*(.82 if x==C2[n] else 1.2),3.3e8,l,fontsize=10,ha='right' if x==C2[n] else 'left')
        for x in (C2[n],.01): a.plot(x,np.interp(np.log(x),np.log(E_),fl),'o',color=BL,ms=9,mec='white',mew=1.5)
        a.set(xscale='log',yscale='log',xlim=(1e-9,1),ylim=(2e8,3e13),xlabel='tilt $\\eta$ of the graviton-loop cut-off',title=TIT[n])
    ax[0].set_ylabel('largest natural cut-off $\\Lambda$ (GeV)')
    f.legend(handles=[Line2D([],[],color=BL,lw=2,label='neutrino flavour (recast)'),Line2D([],[],color=OR,lw=2,label='photon against electron (published)')],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,-.07)); f.tight_layout(); save(f,'fig3_tilt.png')
if '4' in which:
    z_=np.load('grid2.npz'); D,Mu=np.meshgrid(z_['d'],np.r_[8e-5,z_['m'][1:]]); f,ax=plt.subplots(1,2,figsize=(12.8,5.3),sharey=True); lev=np.arange(9,12.3,.25)
    for a,cs,t in zip(ax,('eta','sym'),('Reference case: cut-off tilted by $\\eta=c_2$','Lorentz-symmetric cut-off')):
        A=np.log10(z_['L_'+cs].min(-1)); im=a.contourf(D,Mu,A,levels=lev,cmap='Blues',extend='max'); cs_=a.contour(D,Mu,A,levels=[9.5,10,10.5,11,11.5],colors='white',linewidths=1); [a.text(x,y,'$10^{%s}$'%l,fontsize=10,ha='center',va='center',zorder=5,bbox=dict(fc='white',ec='none',alpha=.8,pad=1.2)) for x,y,l in ([(1.2e-5,.27,'9.5'),(3e-4,1.2e-2,'10'),(5e-3,1.3e-3,'10.5')] if cs=='eta' else [(3.4e-6,1.2e-3,'10.5'),(1.1e-4,1.2e-3,'11'),(1.05e-3,1.2e-3,'11.5')])]
        a.contourf(D,Mu,z_['Sm'],levels=[.21,99],colors=['white'],alpha=.6); a.contour(D,Mu,z_['Sm'],levels=[.21],colors=[SEC],linewidths=1.2)
        a.axvspan(.052,.1,color='#d9d9d9',lw=0,zorder=3); a.axvspan(1e-7,1.6e-6,color='#ececec',lw=0,zorder=3)
        a.text(4e-7,2e-2,'supernova cooling (estimate)',rotation=90,ha='center',va='center',fontsize=9.5,zorder=5); a.text(.072,2e-2,'IceCube limit on $\\delta$',rotation=90,ha='center',va='center',fontsize=9.5,zorder=5); a.text(.045,8,'relic energy shift\nbelow $-0.21$ eV\n(indicative)',ha='right',va='top',fontsize=9.5,zorder=5)
        for n,y in (('A',1.05e-4),('B',.1)): a.plot(1e-2,y,'o',color=OR,ms=10,mec='white',mew=1.6,zorder=6); a.annotate(n,(1e-2,y),xytext=(8,5),textcoords='offset points',weight='bold',zorder=6,bbox=dict(fc='white',ec='none',alpha=.8,pad=1))
        a.set(xscale='log',yscale='log',xlim=(1.01e-7,.0999),ylim=(8e-5,10),xlabel='$\\delta$ (excess speed of $S$)',title=t)
    ax[0].set_ylabel('common offset $\\mu_0^2$ (eV$^2$); bottom edge = 0'); f.subplots_adjust(right=.9,wspace=.06); cb=f.colorbar(im,cax=f.add_axes([.915,.11,.013,.77]),ticks=[9,10,11,12]); cb.set_label('$\\log_{10}$ [largest natural $\\Lambda$ / GeV]'); save(f,'fig4_map.png')
if '5' in which:
    f,ax=plt.subplots(1,2,figsize=(12.5,5),sharey=True); cg=np.geomspace(1e-12,2e-7,60)
    for a,(n,(d,mu,NS)) in zip(ax,BM.items()):
        cc=crit(d); r=[lims('eta',C2[n],d,cc,x,NS=NS) for x in cg]; g=lambda k:np.array([q[k] for q in r]); kf=np.array([ksc(C2[n],x,s0(C2[n],x)**2*x) for x in cg])/3
        topv=np.minimum(np.minimum(g('flav'),g('c13')),g('ksc')/3); a.fill_between(cg,1e6,topv,color=BL,alpha=.10,lw=0)
        a.plot(cg,g('flav'),color=BL,lw=2); a.plot(cg,g('c13'),color=OR,lw=2); a.plot(cg,g('ksc')/3,color=INK,lw=2); a.plot(cg,kf,color=INK,lw=2,ls=(0,(1,1.5)))
        a.axvspan(2e-7,2e-6,color='#d9d9d9',lw=0); a.text(6.3e-7,3e9,'excluded by observation',rotation=90,va='center',ha='center',fontsize=9.5); a.axvline(3.2e-9,**REF); a.text(2.6e-9,6e14,'solitary pulsars prefer $c_{14}$\nto the left of this line\n(conditional)',fontsize=9.5,color=SEC,ha='right',va='top')
        a.text(2e-8,1.5e8,'natural and\ncalculable',fontsize=10.5,ha='center',weight='bold'); a.set(xscale='log',yscale='log',xlim=(1e-12,2e-6),ylim=(1e6,1e15),xlabel='aether coupling $c_{14}$',title=TIT[n])
    ax[0].set_ylabel('cut-off $\\Lambda$ (GeV)')
    f.legend(handles=[Line2D([],[],color=BL,lw=2,label='flavour, $\\eta=c_2$'),Line2D([],[],color=OR,lw=2,label='gravitational-wave speed (wave-number cut-off)'),Line2D([],[],color=INK,lw=2,label='strong coupling / 3, spin-1 speed 1'),Line2D([],[],color=INK,lw=2,ls=(0,(1,1.5)),label='strong coupling / 3, spin-1 speed $s_0$')],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,-.13)); f.tight_layout(); save(f,'fig5_c14.png')
