"""Growth of transverse modes: amplification of the relic vortical (Casimir) norm from z=3000 to 0, relative to the same run with the aether frozen (c1=1 => khronometric/hypersurface-orthogonal limit).
Writes out/a3_scan.json after every block."""
from vecmod import *; from multiprocessing import Pool; import json,os,time
CC={'B':2.46980e-3,'A':2.80282e-4}
def job(j):
    b,c2,k,c1,c14,seed=j
    try: return run(cosmo(b,c2,nq=12),k,c1,c14=c14,seed=seed)[:3]
    except Exception as e: return (float('nan'),)*3
if __name__=='__main__':
    KS=[3e-4,6e-4,1e-3,2e-3,4e-3,1e-2,2e-2,5e-2,.1]; O={}
    J=[]
    for b,cs in (('B',[2.4706e-3,2.6e-3,2.8e-3,3.087e-3,3.3e-3,3.45e-3,3.6e-3]),('A',[2.8031e-4,3e-4,3.3e-4,3.6e-4,1e-3])):
        for c2 in cs:
            for k in KS: 
                J.append((b,c2,k,1.,0.,'boost'))
                for c1 in [0.,1e-9,1e-8,1e-7,2e-7,1e-6,1e-5,3e-5,1e-4,3e-4,1e-3,2.5e-3,1e-2]:
                    if k>.03 and c1>1e-5: continue
                    J.append((b,c2,k,c1,0.,'boost'))
    J.sort(key=lambda j:-j[2]); t=time.time(); fn='out/a3_scan.json'
    if os.path.exists(fn): O={tuple(x[0]):x[1] for x in json.load(open(fn))}
    J=[j for j in J if j not in O]; print(len(J),'runs',flush=True)
    with Pool(5) as P:
        for n,(j,r) in enumerate(zip(J,P.imap(job,J,chunksize=1))):
            O[j]=[float(x) for x in r]
            if n%25==0 or n==len(J)-1: json.dump([[list(a),b] for a,b in O.items()],open(fn,'w')); print(n,'%.0fs'%(time.time()-t),flush=True)
