"""several posteriors with one emulator. usage: batch.py <m> <w> <nstep> <data:mode:cut:full> ...  (data: BKP, Pth, JLA)"""
from posts import *
from desemu import DesFull
D={'noBK':'noBK','BKP':'BKP','Pth':'BKP+lens+DES+Pth','JLA':'BKP+lens+DES+JLA'}; m,w,n=sys.argv[1],sys.argv[2],int(sys.argv[3]); e=PEmu(m,w)
for a in sys.argv[4:]: d,mode,cut,full=a.split(':'); go(m,w,D[d],mode,None if cut=='-' else float(cut),n,full=='1',emu=e)
