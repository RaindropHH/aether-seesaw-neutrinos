"""machinery test for the fit design: ae_x wrapper with 0<=x; B at x=1e-4 and on a c2 grid (CMB+DESI)"""
import sys,json; import aefit; from fitlib import *; import fitlib; aefit.install()
if __name__=='__main__':
    os.environ['PYTHONPATH']=os.getcwd()+':'+F+'/setup'; L=Likes(COMBO['CMB']+['desi']); pl=pool(12,2); Q=json.load(open('fitpts.json'))['B c2=2.6e-3']; O={}
    for x in (1e-4,.25,1.):
        r=fitlib.minimise(L,pl,{**BASE,**PREC['fit'],'ae_mu0sq':.1,'N_ncdm':1,'ae_x':x},class_dir=F+'/class_aether',x0=Q['params'],q0=Q['nuis'],verbose=False); p=aefit.convert({**r['fixed'],**r['params']})
        O[x]=r; print('B x=%g c2=%.4e chi2 %.2f'%(x,p['ae_c2'],r['chi2_total_smooth_lowE']),{k:round(v,2) for k,v in r['chi2'].items()},'steps',[tuple(round(a,2) for a in h) for h in r['history']],'%.0fs'%r['seconds'],flush=True)
    json.dump(O,open('fitpts_x.json','w'),default=float)
