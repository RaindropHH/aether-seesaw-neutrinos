"""hold-out test of the emulator on the focused design: difference of chi2 (emulated - direct EFTCAMB run) for plik-lite+lowl+lensing, in ranges of chi2. usage: t_emu.py <m> <w> <hold>"""
from pubfit import *
m,w,h=sys.argv[1],sys.argv[2],int(sys.argv[3]); e=PEmu(m,w,hold=h); print('robust scale of TT residual %.2g'%e.s0,'fraction of points with weight<.2: %.2f'%(e.wr<.2).mean());print(m,w,'fitted points',e.n,'columns',e.ncol,'held out',len(e.held))
keys=['lowTT','lowEE','pliklite','pr3lens']; F=Fast(keys,e); L=Likes(keys); r=[]
for x,d in e.held:
    a=L.chi2s({'A_planck':1.0},{k:d[k] for k in CL}); b=F.parts(x[None],{'A_planck':np.array([1.])}); r.append([b[k][0]-a[k] for k in keys]+[sum(a.values()),x[6],x[7]])
r=np.array(r); c=r[:,4]; T=r[:,:4].sum(1)
for lo,hi in ((0,1025),(1025,1050),(1050,1100),(1100,1e9)):
    k=(c>=lo)&(c<hi); print('chi2 %g-%g: n=%d'%(lo,hi,k.sum()),'mean %.2f rms %.2f'%(T[k].mean(),np.sqrt((T[k]**2).mean())) if k.any() else '','by part',np.round(np.sqrt((r[k,:4]**2).mean(0)),2) if k.any() else '')
if len(sys.argv)>4:
    for i in np.argsort(-abs(T))[:18]: print('A %.4f lr %.2f chi2 %.0f err %.2f'%(r[i,5],r[i,6],c[i],T[i]),np.round((e.held[i][0][:6]-X0-SL*e.held[i][0][6])/SC,1))
    k=abs(T)<2; print('small errors at A,lr',np.round(r[k,5:7],3).tolist())
