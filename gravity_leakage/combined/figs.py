from grid import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
INK,SEC='#191919','#666666'; BL,OR,AQ='#257de0','#f47230','#00b894'
plt.rcParams.update({'font.size':10.5,'axes.edgecolor':'#bbbbbb','axes.labelcolor':INK,'text.color':INK,'xtick.color':SEC,'ytick.color':SEC,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':11.5,'axes.titlelocation':'left','savefig.dpi':170})
LN={'O4':'Lorentz-symmetric cut-off','k':'cut-off on wave number only','c2':'new physics violates Lorentz symmetry by $\\sim c_2$','LV':'new physics violates it fully, gravity included'}
CO={'O4':BL,'k':OR,'c2':AQ,'LV':INK}; MK={'O4':'o','k':'s','c2':'D','LV':'X'}
E1,E2=1e7,2.2e8
# ---------- 1. ladder
rows=[('tau','neutrino flavour ratios\n(criterion computed, not published)'),('egam','photon against electron speed\n(published)'),('nue','neutrino against electron speed\n(published)'),('c13','speed of gravitational waves\n(published)'),('ksc','aether strong coupling\n(theory breaks down)')]
f,ax=plt.subplots(1,2,figsize=(13,5.6),sharey=True)
for a,(n,d,mu,NS) in zip(ax,(('A',1e-2,0.,2),('B',1e-2,.1,3))):
    c2=c2req(d,mu); cc=ccrit(d); a.axvspan(1e5,E1,color='#e3e3e3',lw=0); a.axvspan(E1,E2,color='#f1f1f1',lw=0); a.axvline(1e11,color=SEC,lw=1,ls=':')
    for i,(k,_) in enumerate(rows):
        for q,sch in enumerate(('O4','k','c2','LV')):
            if k=='ksc' and q: continue
            v=lim2(sch,c2,2e-7,d,cc,NS=NS)[k]; y=-i+.27-.18*q if k!='ksc' else -i
            a.plot([1e5,v],[y,y],color='#d9d9d9',lw=1.2,zorder=1); a.plot(v,y,MK[sch],color=CO[sch] if k!='ksc' else '#ffffff',mec='white' if k!='ksc' else INK,ms=8.5,mew=1.3,zorder=3)
    a.set(xscale='log',xlim=(1e6,1e15),ylim=(-4.6,.65),xlabel='largest natural cut-off $\\Lambda$ (GeV)',title=f'Benchmark {n}: $\\delta=0.01$, $\\mu_0^2={mu:g}$ eV$^2$, $c_2={c2:.1e}$'.replace('e-0','\\times10^{-')[:-1]+'}$')
    a.set_yticks([-i for i in range(5)],[r[1] for r in rows]); a.tick_params(axis='y',length=0,labelcolor=INK)
    a.text(3.2e6,-4.55,'IceCube energies',fontsize=8.5,color=SEC,va='bottom',ha='center',rotation=90); a.text(4.7e7,-4.55,'220 PeV event',fontsize=8.5,color=SEC,va='bottom',ha='center',rotation=90); a.text(8.5e10,-4.5,'value used\nin the paper',fontsize=8.5,color=SEC,va='bottom',ha='right')
f.legend(handles=[Line2D([],[],color=CO[s],marker=MK[s],ls='',ms=8,mec='white',label=LN[s]) for s in LN],loc='lower center',ncol=4,frameon=False,fontsize=9.3,bbox_to_anchor=(.53,-.045))
f.suptitle('How high can the cut-off be? Each marker is the point where a loop effect reaches its limit',x=.012,ha='left',fontsize=13); f.tight_layout(rect=(0,.03,1,.98)); f.savefig(H+'/fig1_cutoff_limits.png',bbox_inches='tight'); plt.close(f)
# ---------- 2. map
z_=np.load(H+'/grid.npz'); D,Mu=np.meshgrid(z_['d'],np.r_[8e-5,z_['m'][1:]]); f,ax=plt.subplots(1,2,figsize=(13,5.7),sharey=True); lev=np.arange(8.5,12.26,.25)
for a,sch in zip(ax,('O4','k')):
    A=np.log10(z_['L_'+sch].min(-1)); im=a.contourf(D,Mu,A,levels=lev,cmap='Blues',extend='both')
    cs=a.contour(D,Mu,A,levels=[9,9.5,10,10.5,11,11.5],colors='white',linewidths=1)
    for x,l in (((3.6e-5,'10^{10.5}'),(5e-4,'10^{11}'),(5.8e-3,'10^{11.5}')) if sch=='O4' else ((1.2e-5,'10^{9.5}'),(8.7e-4,'10^{10}'),(2e-2,'10^{10.5}'))): a.text(x,2.6e-4,f'${l}$',fontsize=9.5,ha='center',va='center',bbox=dict(fc='white',ec='none',alpha=.85,pad=1.5),zorder=5)
    a.contourf(D,Mu,z_['Sm'],levels=[.21,99],colors=['white'],alpha=.55); a.contourf(D,Mu,z_['Sm'],levels=[.21,99],colors='none',hatches=['\\\\\\'])
    c=a.contour(D,Mu,z_['creq'],levels=[6.3e-4,1.6e-3],colors=[OR],linewidths=2,linestyles=['--','-'])
    a.axvspan(.052,.1,color='#d9d9d9',lw=0,zorder=3); a.axvspan(1e-7,1.6e-6,facecolor='#f4f4f4',edgecolor='#aaaaaa',hatch='//',lw=0,zorder=3)
    a.text(4e-7,1.5e-2,'supernova cooling (estimate)',rotation=90,ha='center',va='center',fontsize=9,zorder=5,bbox=dict(fc='white',ec='none',pad=2)); a.text(.073,1.5e-2,'IceCube limit on $\\delta$',rotation=90,ha='center',va='center',fontsize=9,zorder=5)
    a.text(.045,7.2,'energy shift below $-0.21$ eV\n(indicative)',ha='right',va='top',fontsize=8.5,zorder=5,bbox=dict(fc='white',ec='none',alpha=.85,pad=2))
    for n,y in (('A',1.05e-4),('B',.1)): a.plot(1e-2,y,'o',color=INK,ms=8,mec='white',mew=1.5,zorder=6); a.annotate(n,(1e-2,y),xytext=(7,5),textcoords='offset points',weight='bold',zorder=6)
    a.set(xscale='log',yscale='log',xlim=(1.01e-7,.0999),ylim=(8e-5,10),xlabel='$\\delta$ (excess speed of $S$)',title=LN[sch][0].upper()+LN[sch][1:]); a.grid(False)
ax[0].set_ylabel('common offset $\\mu_0^2$ (eV$^2$); bottom edge = 0')
f.subplots_adjust(left=.06,right=.9,bottom=.2,top=.86,wspace=.06); cb=f.colorbar(im,cax=f.add_axes([.915,.2,.013,.66]),ticks=range(9,13)); cb.set_label('$\\log_{10}$ of the largest natural $\\Lambda$ (GeV)')
f.legend(handles=[Line2D([],[],color=OR,lw=2,label='above: needs $c_2>1.6\\times10^{-3}$ (over the 95% cosmology limit, neutrino mass free)'),Line2D([],[],color=OR,lw=2,ls='--',label='above: needs $c_2>6.3\\times10^{-4}$ (over the 95% limit, massless neutrinos)')],loc='lower center',ncol=2,frameon=False,fontsize=9.3,bbox_to_anchor=(.48,.03))
f.suptitle('Largest natural cut-off, with the $c_2$ that keeps the preferred frame stable',x=.06,ha='left',y=.965,fontsize=13); f.savefig(H+'/fig2_parameter_map.png'); plt.close(f)
# ---------- 3. c14 - Lambda window
f,ax=plt.subplots(1,2,figsize=(13,5.5),sharey=True); cg=np.geomspace(1e-13,2e-7,90)
for a,(n,d,mu,NS) in zip(ax,(('A',1e-2,0.,2),('B',1e-2,.1,3))):
    c2=c2req(d,mu); cc=ccrit(d); r={s:{k:np.array([lim2(s,c2,x,d,cc,NS=NS)[k] for x in cg]) for k in ('tau','c13','ksc','egam')} for s in ('O4','k')}
    top={s:np.minimum.reduce([r[s][k] for k in r[s]]) for s in r}
    a.fill_between(cg,E2,np.maximum(top['O4'],E2),color=BL,alpha=.16,lw=0); a.fill_between(cg,E2,np.maximum(np.minimum(top['k'],top['O4']),E2),color=BL,alpha=.30,lw=0)
    a.plot(cg,r['O4']['ksc'],color=INK,lw=2)
    for s in ('O4','k'):
        a.plot(cg,r[s]['tau'],color=CO[s],lw=2); a.plot(cg,r[s]['c13'],color=CO[s],lw=2,ls='--')
    a.axhspan(1e6,E2,color='#efefef',lw=0); a.axhline(E1,color=SEC,lw=1,ls=':'); a.text(1.9e-7,1.15e7,'top of IceCube energies',fontsize=8.5,color=SEC,ha='right',va='bottom'); a.text(1.9e-7,1.9e8,'220 PeV event',fontsize=8.5,color=SEC,va='top',ha='right')
    a.axvline(2e-7,color=INK,lw=1.2); a.axvspan(2e-7,2e-6,color='#d9d9d9',lw=0); a.text(6.3e-7,3e9,'excluded by observation',rotation=90,va='center',ha='center',fontsize=9)
    a.axvline(3.2e-9,color=SEC,lw=1,ls=':'); a.text(2.7e-9,1.6e6,'solitary pulsars prefer\nsmaller $c_{14}$ (not rigorous)',fontsize=8.5,color=SEC,ha='right',va='bottom')
    a.text(1.6e-12,1.2e9,'aether strongly coupled\n(calculation fails)',fontsize=9.5,ha='center',va='center')
    a.text(2.6e-8,1.4e9,'open window',fontsize=10.5,weight='bold',ha='center')
    a.set(xscale='log',yscale='log',xlim=(1e-13,2e-6),ylim=(1e6,1e15),xlabel='aether coupling $c_{14}$',title='Benchmark %s ($c_2=%s$, spin-1 speed = 1)'%(n,{'A':'2.8\\times10^{-4}','B':'2.4\\times10^{-3}'}[n]))
ax[0].set_ylabel('cut-off $\\Lambda$ (GeV)')
f.legend(handles=[Line2D([],[],color=INK,lw=2,label='strong coupling')]+[Line2D([],[],color=CO[s],lw=2,ls=l,label=f'{t}, {LN[s]}') for l,t in (('-','flavour'),('--','gravitational-wave speed')) for s in ('O4','k')]+[Patch(color=BL,alpha=.42,label='open with both cut-offs'),Patch(color=BL,alpha=.16,label='open with the Lorentz-symmetric one only')],loc='lower center',ncol=3,frameon=False,fontsize=9.3,bbox_to_anchor=(.5,-.12))
f.suptitle('Window for the cut-off against the aether coupling $c_{14}$',x=.012,ha='left',fontsize=13); f.tight_layout(rect=(0,.03,1,.98)); f.savefig(H+'/fig3_window_c14.png',bbox_inches='tight'); plt.close(f)
