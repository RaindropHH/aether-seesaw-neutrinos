"""Figures 2-5 of version 2.  Style and flavour/photon calculations as in ../final/figs2.py; aether loops and strong coupling from common_fm.py.  Figure 1 (matter integrands) is unchanged."""
from common_fm import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
INK,SEC='#191919','#666666'; BL,OR,AQ='#257de0','#f47230','#00b894'; OUT=__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../../papers/gravity_leakage/figures/'
plt.rcParams.update({'font.size':11,'axes.edgecolor':'#bbbbbb','axes.labelcolor':INK,'text.color':INK,'xtick.color':SEC,'ytick.color':SEC,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':12,'axes.titlelocation':'left','savefig.dpi':190,'axes.axisbelow':True})
REF=dict(color=SEC,lw=1.5,ls=(0,(6,4))); DASH=(0,(5,2)); TIT={'A':'Benchmark A','B':'Benchmark B'}; which=sys.argv[1:] or list('2345')
def save(f,n): f.savefig(OUT+n,bbox_inches='tight',facecolor='white'); plt.close(f)
if '2' in which:
    CS=[('sym',None,BL,'o','(i) Lorentz-symmetric cut-off'),('k',None,OR,'s','(ii) wave-number cut-off, Einstein part subtracted'),('eta',None,AQ,'D','(iii) cut-off tilted by $\\eta=c_2$ (reference case)'),('full',None,INK,'X','(iv) wave-number cut-off on everything')]
    rows=[('flav','neutrino flavour\n(recast by me)',0),('egam','photon against electron\n(published)',0),('nue','neutrino against electron\n(published, one event)',0),('c13','gravitational-wave speed,\nkhronon (published)',0),('c13','gravitational-wave speed,\nvector, $c_1=c_2$ (published)',2),('ksc','strong coupling / 3,\nkhronon',0),('ksc','strong coupling / 3,\nvector, smallest $c_1$',1)]
    f,ax=plt.subplots(1,2,figsize=(12.5,7),sharey=True)
    for a,(n,(d,mu,NS)) in zip(ax,BM.items()):
        cc=crit(d); a.axvline(1e10,**REF)
        for i,(k,_,kd) in enumerate(rows):
            for q,(cs,e,co,mk,_) in enumerate(CS):
                if k=='ksc' and q: continue
                v=lims2(cs,C2[n],d,cc,NS=NS,c1=KIND(n)[kd][1])[k]; v=v/3 if k=='ksc' else v; y=-i+(.27-.18*q if k!='ksc' else 0); a.plot([1e7,v],[y,y],color='#dddddd',lw=1.2,zorder=1); a.plot(v,y,mk,color=co if k!='ksc' else '#ffffff',mec='white' if k!='ksc' else INK,ms=9,mew=1.4,zorder=3)
        a.set(xscale='log',xlim=(3e7,1e15),ylim=(-6.95,.6),xlabel='largest natural cut-off $\\Lambda$ (GeV)'); a.set_title(TIT[n]+f': $\\delta=0.01$, $\\mu_0^2={mu:g}$ eV$^2$, $c_2='+{'A':'2.80\\times10^{-4}$','B':'2.47\\times10^{-3}$'}[n])
        a.set_yticks([-i for i in range(len(rows))],[r[1] for r in rows]); a.tick_params(axis='y',length=0,labelcolor=INK); a.text(8.3e9,-6.8,'$10^{10}$ GeV, used in\nthe theory paper',fontsize=9,color=SEC,ha='right',va='bottom')
    f.legend(handles=[Line2D([],[],color=c,marker=m,ls='',ms=9,mec='white',label=l) for _,_,c,m,l in CS],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.55,-.08)); f.tight_layout(); save(f,'fig2_limits.png')
if '3' in which:
    f,ax=plt.subplots(1,2,figsize=(12.5,4.9),sharey=True); E_=np.geomspace(1e-9,1,90)
    for a,(n,(d,mu,NS)) in zip(ax,BM.items()):
        cc=crit(d); l=s0(C2[n],2e-7); fl,eg=[],[]
        for e in E_:
            u,v,_=coef2('eta',C2[n],2e-7,eta=e); fl.append(top(lambda L:abs(lowE(L,u,v)[0]),cc)); eg.append(top(lambda L:abs(lowE(L,u,v)[1]),C6))
        g1,g2=lamc13(k13('k',l)),lamc13(k13('k',l,l)); a.axhspan(g2,g1,color='#e4e4e4',lw=0,zorder=0); a.text(1.3e-9,np.sqrt(g1*g2),'gravitational-wave speed',fontsize=9.5,color=SEC,ha='left',va='center')
        a.axhline(1e10,**REF); a.text(1.3e-9,7.5e9,'$10^{10}$ GeV, used in the theory paper',fontsize=9.5,color=SEC,va='top')
        a.plot(E_,fl,color=BL,lw=2); a.plot(E_,eg,color=OR,lw=2)
        for x,lb in ((C2[n],'$\\eta=c_2$'),(.01,'$\\eta=\\delta$')): a.axvline(x,color='#cccccc',lw=1,zorder=0); a.text(x*(.82 if x==C2[n] else 1.2),3.3e8,lb,fontsize=10,ha='right' if x==C2[n] else 'left')
        for x in (C2[n],.01): a.plot(x,np.interp(np.log(x),np.log(E_),fl),'o',color=BL,ms=9,mec='white',mew=1.5)
        a.set(xscale='log',yscale='log',xlim=(1e-9,1),ylim=(2e8,3e13),xlabel='tilt $\\eta$ of the graviton-loop cut-off',title=TIT[n])
    ax[0].set_ylabel('largest natural cut-off $\\Lambda$ (GeV)')
    f.legend(handles=[Line2D([],[],color=BL,lw=2,label='neutrino flavour (recast)'),Line2D([],[],color=OR,lw=2,label='photon against electron (published)'),plt.Rectangle((0,0),1,1,color='#e4e4e4',label='gravitational-wave speed, khronon (top) to vector with $c_1=c_2$ (bottom)')],loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,-.07)); f.tight_layout(); save(f,'fig3_tilt.png')
if '4' in which:
    z_=np.load('grid_fm.npz'); D,Mu=np.meshgrid(z_['d'],np.r_[8e-5,z_['m'][1:]]); f,ax=plt.subplots(1,2,figsize=(12.8,5.3),sharey=True); lev=np.arange(9,12.3,.25)
    for a,cs,t in zip(ax,('eta','sym'),('Reference case: cut-off tilted by $\\eta=c_2$','Lorentz-symmetric cut-off')):
        A=np.log10(z_['khr_'+cs].min(-1)); im=a.contourf(D,Mu,A,levels=lev,cmap='Blues',extend='max'); a.contour(D,Mu,A,levels=[9.5,10,10.5,11,11.5],colors='white',linewidths=1); [a.text(x,y,'$10^{%s}$'%l,fontsize=10,ha='center',va='center',zorder=5,bbox=dict(fc='white',ec='none',alpha=.8,pad=1.2)) for x,y,l in ([(1.2e-5,.27,'9.5'),(3e-4,1.2e-2,'10'),(5e-3,1.3e-3,'10.5')] if cs=='eta' else [(3.4e-6,1.2e-3,'10.5'),(1.1e-4,1.2e-3,'11'),(1.05e-3,1.2e-3,'11.5')])]
        a.contourf(D,Mu,z_['Sm'],levels=[.21,99],colors=['white'],alpha=.6); a.contour(D,Mu,z_['Sm'],levels=[.21],colors=[SEC],linewidths=1.2)
        a.axvspan(.052,.1,color='#d9d9d9',lw=0,zorder=3); a.axvspan(1e-7,1.6e-6,color='#ececec',lw=0,zorder=3)
        a.text(4e-7,2e-2,'supernova cooling (estimate)',rotation=90,ha='center',va='center',fontsize=9.5,zorder=5); a.text(.072,2e-2,'IceCube limit on $\\delta$',rotation=90,ha='center',va='center',fontsize=9.5,zorder=5); a.text(.045,8,'relic energy shift\nbelow $-0.21$ eV\n(indicative)',ha='right',va='top',fontsize=9.5,zorder=5)
        for n,y in (('A',1.05e-4),('B',.1)): a.plot(1e-2,y,'o',color=OR,ms=10,mec='white',mew=1.6,zorder=6); a.annotate(n,(1e-2,y),xytext=(8,5),textcoords='offset points',weight='bold',zorder=6,bbox=dict(fc='white',ec='none',alpha=.8,pad=1))
        a.set(xscale='log',yscale='log',xlim=(1.01e-7,.0999),ylim=(8e-5,10),xlabel='$\\delta$ (excess speed of $S$)',title=t)
    ax[0].set_ylabel('common offset $\\mu_0^2$ (eV$^2$); bottom edge = 0'); f.subplots_adjust(right=.9,wspace=.06); cb=f.colorbar(im,cax=f.add_axes([.915,.11,.013,.77]),ticks=[9,10,11,12]); cb.set_label('$\\log_{10}$ [largest natural $\\Lambda$ / GeV]'); save(f,'fig4_map.png')
if '5' in which:
    f,ax=plt.subplots(1,2,figsize=(12.5,5.2),sharey=True); cg=np.geomspace(1e-13,2e-7,80)
    for a,(n,(d,mu,NS)) in zip(ax,BM.items()):
        cc=crit(d); K=[[lims2('eta',C2[n],d,cc,x,NS=NS,c1=c1) for x in cg] for _,c1 in KIND(n)]; g=lambda i,k:np.array([q[k] for q in K[i]])
        a.fill_between(cg,1e8,np.minimum(np.minimum(g(0,'flav'),g(0,'c13')),g(0,'ksc')/3),color=BL,alpha=.10,lw=0)
        a.plot(cg,g(0,'flav'),color=BL,lw=2); a.plot(cg,g(0,'c13'),color=OR,lw=2); a.plot(cg,g(2,'c13'),color=OR,lw=2,ls=DASH); a.plot(cg,g(0,'ksc')/3,color=INK,lw=2); a.plot(cg,g(1,'ksc')/3,color=INK,lw=2,ls=DASH)
        a.axvspan(2e-7,2e-6,color='#d9d9d9',lw=0); a.text(6.3e-7,3e10,'excluded by observation',rotation=90,va='center',ha='center',fontsize=9.5); a.axvline(3.2e-9,**REF); a.text(2.4e-9,6e14,'solitary pulsars prefer $c_{14}$\nto the left of this line\n(conditional)',fontsize=9.5,color=SEC,ha='right',va='top')
        a.text(1.5e-10,1e9,'natural and calculable\n(khronon)',fontsize=10.5,ha='center',va='center',weight='bold'); a.set(xscale='log',yscale='log',xlim=(1e-13,2e-6),ylim=(1e8,1e15),xlabel='aether coupling $c_{14}$',title=TIT[n])
    ax[0].set_ylabel('cut-off $\\Lambda$ (GeV)')
    f.legend(handles=[Line2D([],[],color=BL,lw=2,label='flavour, $\\eta=c_2$ (any $c_1$)'),Line2D([],[],color=OR,lw=2,label='gravitational-wave speed, khronon'),Line2D([],[],color=INK,lw=2,label='strong coupling / 3, khronon'),Line2D([],[],color=OR,lw=2,ls=DASH,label='gravitational-wave speed, vector with $c_1=c_2$'),Line2D([],[],color=INK,lw=2,ls=DASH,label='strong coupling / 3, vector with the smallest $c_1$')],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,-.18)); f.tight_layout(); save(f,'fig5_c14.png')
