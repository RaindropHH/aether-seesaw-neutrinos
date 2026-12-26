from run import *
from fitlib import *
def rows(R0=None):
    R0=R0 or load_all(); o=[]
    for n,r in R0.items():
        j=r['job']; c=dict(r['chi2']); s=r['chi2_total_smooth_lowE']; kl=[k for k in c if k.startswith('lowEE')][0]
        c[kl]=s-r['chi2_prior']-sum(v for k,v in c.items() if k!=kl); c['calib prior']=r['chi2_prior']
        o.append(dict(name=n,data=j['data'],nl=j['nl'],model=j['model'],coord=j['coord'],chi2=s,c2=r['c2'],c2_crit=r['c2_crit'],nfree=r['nfree'],mu0sq=r['fixed'].get('ae_mu0sq'),x=r['c2']/r['c2_crit']-1 if r['c2_crit'] else None,split=c,params=r['params'],nuis=r['nuis'],derived=r['derived'],last_step=r['history'][-1],iters=len(r['history']),seconds=r['seconds']))
    return o
if __name__=='__main__':
    order=list(__import__('jobs').J); O=sorted(rows(),key=lambda r:order.index(r['name'])); ref={(r['data'],r['nl']):r['chi2'] for r in O if r['model']=='massless' and r['coord']==''}
    for r in O:
        d=r['chi2']-ref.get((r['data'],r['nl']),np.nan)
        print('%-52s %10.3f d=%+7.2f c2=%.3e x=%s'%(r['name'],r['chi2'],d,r['c2'],'%6.3f'%r['x'] if r['x'] is not None else '  -   '),' '.join('%.2f'%v for v in r['split'].values()),'| tau %.4f As %.4f H0 %.2f Om %.4f s8 %.4f'%(r['params']['tau_reio'],r['params']['ln10^{10}A_s'],r['derived']['H0'],r['derived']['Omega_m'],r['derived']['sigma8']),{k:round(v,4) for k,v in r['params'].items() if k in('A_L','Alens_smooth')} or '')
