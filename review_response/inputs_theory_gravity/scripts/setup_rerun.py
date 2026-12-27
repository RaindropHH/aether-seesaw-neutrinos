"""Patches the copies in rerun/<set>_<M>/gl (made with cp from gravity_leakage/, see run_rerun.sh) : SM inputs, reduced Planck mass. Nothing else changes."""
import sys,re,os; sys.dont_write_bytecode=True
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,W+'/scripts'); from sm_inputs import SETS,MU0
for v in SETS:
    s=SETS[v]
    for M in ('2.4e18','2.4353e18'):
        d=f'{W}/rerun/{v}_{M}/gl'
        def sub(f,pairs):
            t=open(d+'/'+f).read()
            for a,b in pairs: assert a in t,(f,a); t=t.replace(a,b)
            open(d+'/'+f,'w').write(t)
        sub('calc_hidden/rge.py',[('[.4626,.6478,1.1666,.937,.0155,.0100]',repr([float(x) for x in s])),('MZ=173.;','MZ=%r;'%MU0[v]),('g1,g2=.4626*np.sqrt(.6),.6478','g1,g2=%r*np.sqrt(.6),%r'%(float(s[0]),float(s[1]))),('g3=1.1666;','g3=%r;'%float(s[2])),('np.log(2/173.)','np.log(2/%r)'%MU0[v])])
        sub('combined/lib.py',[('M=2.4e18;','M=%s;'%M)]); sub('calc_hidden/final_numbers.py',[('M=2.4e18;','M=%s;'%M)])
