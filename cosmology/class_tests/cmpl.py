from T import *
CL={'output':'tCl,pCl,lCl,mPk','lensing':'yes','l_max_scalars':2600,'P_k_max_1/Mpc':1.,'non_linear':'hmcode','hmcode_version':'2015'}
FIT={'l_logstep':1.025,'l_linstep':20,'l_max_g':40,'l_max_ur':35,'l_max_pol_g':60,'ur_fluid_approximation':2,'ur_fluid_trigger_tau_over_tau_k':130.,'radiation_streaming_approximation':2,'radiation_streaming_trigger_tau_over_tau_k':240.}
def cl(r,s,q): return r[s+'_'+q]
def dif(a,b,s='l',lmax=2500,z=0):
    """max relative difference of a wrt b in l bands; TE relative to sqrt(TT EE)"""
    if 'error' in a: return 'ERROR '+a['error'][-200:]
    if 'error' in b: return 'ERROR(ref) '+b['error'][-200:]
    l=np.arange(lmax+1); o=[]
    for q in ('tt','te','ee','pp'):
        d=a[s+'_'+q][:lmax+1]-b[s+'_'+q][:lmax+1]; n=np.sqrt(b[s+'_tt'][:lmax+1]*b[s+'_ee'][:lmax+1]) if q=='te' else b[s+'_'+q][:lmax+1]
        o.append(q+' '+' '.join('%.1e'%abs(d[(l>=x)&(l<=y)]/n[(l>=x)&(l<=y)]).max() for x,y in ((2,29),(30,lmax))))
    k=a['kk']; P=a['plin%g'%z]/b['plin%g'%z]-1; o.append('Plin %.1e'%abs(P).max())
    if 'pnl%g'%z in a: o.append('Pnl %.1e'%abs(a['pnl%g'%z]/b['pnl%g'%z]-1).max())
    return ' | '.join(o)
