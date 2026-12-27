"""Published flavour contours read from the vector graphics of the arXiv sources (svg/ = pdftocairo -svg of
2510.24957 Measurement_11yrs_flav_SPL_and_BPL.pdf, 2612.41336 flavor_triangle.pdf, 2011.03561 flavor_scan_...pdf).
Test-statistic surface of MESE: polynomial of degree 2-4 around the best fit through the 68% (2.28) and 95% (5.99) contours."""
import re,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__))
def paths(f):
    t=open(H+'/svg/%s.svg'%f).read(); r=[]
    for m in re.finditer(r'<path ([^>]*)/>',t):
        a=' '+m.group(1); st=re.search(r'stroke:([^;]*);',a); d=re.search(r' d="([^"]*)"',a).group(1)
        if not st or st.group(1)=='none': continue
        w=float(re.search(r'stroke-width:([\d.]*)',a).group(1)); p=[np.array([[float(q) for q in s.split()[-2:]] for s in re.findall(r'[MLC] ?([-\d. ]+)',seg)]) for seg in re.findall(r'M[^M]*',d)]
        for q in p: r.append((w,st.group(1).split(',')[0],'dash' in a and 'none' not in re.search(r'stroke-dasharray:([^;]*)',a).group(1),q))
    return r
def tern(p,A,B,C):
    """corners A: f_e=0,f_mu=0 (left), B: f_e=1 (right), C: f_mu=1 (top) -> (f_e,f_mu,f_tau)"""
    M=np.array([[A[0],B[0],C[0]],[A[1],B[1],C[1]],[1,1,1]]); s=np.linalg.solve(M,np.c_[p,np.ones(len(p))].T); return np.array([s[1],s[2],s[0]]).T
def get():
    o={}; q=paths('bpl'); K=((110.160156,184.171875),(775.441406,184.171875),(442.800781,760.320312))
    for w,c,d,p in q:
        if w==5.5: o.setdefault('BPL95' if d else 'BPL68',[]).append(tern(p,*K))
        if w==3.5 and len(p)>20: o.setdefault('SPL95' if d else 'SPL68',[]).append(tern(p,*K))
    q=paths('new'); K=((55.026903,65.275366),(396.639568,65.275366),(225.833235,361.118036))
    for w,c,d,p in q:
        if w==2.8 and len(p)>20: o.setdefault('ISV95' if d else 'ISV68',[]).append(tern(p,*K))
    q=paths('hese'); K=((118.867188,202.964844),(491.621094,202.964844),(305.246094,202.964844+372.753906*3**.5/2))
    for w,c,d,p in q:
        if w==2 and c=='rgb(0%' and len(p)>3 and p[:,1].max()>200: o.setdefault('HESE95' if d else 'HESE68',[]).append(tern(p,*K))
    return {k:np.concatenate(v) for k,v in o.items()}
CT=get()
def surface(tag,bf):
    a,b=CT[tag+'68'],CT[tag+'95']; P=np.r_[a,b]; T=np.r_[np.full(len(a),2.28),np.full(len(b),5.99)]; ex=[(i,j) for n in(2,3,4) for i in range(n+1) for j in[n-i]]
    f=lambda q:np.array([(q[...,0]-bf[0])**i*(q[...,1]-bf[1])**j for i,j in ex]).T
    A=f(P); lam=1e-5; c=np.linalg.solve(A.T@A+lam*np.eye(len(ex))*len(P)*np.array([(.3)**(2*(i+j)) for i,j in ex]),A.T@T); return lambda q:f(np.atleast_2d(q))@c,np.abs(A@c-T).max()
MESE,_e1=surface('BPL',(.30,.37)); MESES,_e2=surface('SPL',(.28,.36))
if __name__=='__main__':
    for k,v in sorted(CT.items()): print(k,'points',len(v),'f_e %.2f-%.2f f_mu %.2f-%.2f f_tau %.2f-%.2f'%tuple(x for i in range(3) for x in(v[:,i].min(),v[:,i].max())))
    print('polynomial surface, largest error on the contours: BPL %.2f, SPL %.2f'%(_e1,_e2)); s=np.linspace(0,1,501); et=np.c_[s,1-s,0*s]; ee=np.c_[0*s,s,1-s]
    print('BPL: smallest TS at f_tau=0: %.2f (published 91.9%% -> 5.03); f_e=0: %.2f (98.7%% -> 8.69); neutron decay (.55,.17): %.2f (95.3%% -> 6.12)'%(MESE(et).min(),MESE(ee).min(),MESE((.55,.17,.28))[0]))
    print('SPL: smallest TS at f_tau=0: %.2f; f_e=0: %.2f'%(MESES(et).min(),MESES(ee).min()))
    for lab,p in (('f_tau=0, (0.35:0.65:0)',(.35,.65,0)),('(0.5:0.5:0)',(.5,.5,0)),('(0.6:0.4:0)',(.6,.4,0))): print('  ',lab,'TS BPL %.2f SPL %.2f'%(MESE(p)[0],MESES(p)[0]))
    z=np.load(H+'/hese_triangle.npz'); g,L=z['g'],z['L']; from scipy.interpolate import griddata
    T=2*(L.max()-L)
    for k in ('HESE68','HESE95'): v=griddata(g[:,:2],T,np.clip(CT[k][:,:2],0,1)); v=v[np.isfinite(v)]; print('my HESE likelihood on the published',k,'contour: TS median %.2f, 16-84%% %.2f-%.2f, range %.2f-%.2f'%(np.median(v),*np.percentile(v,(16,84)),v.min(),v.max()))
