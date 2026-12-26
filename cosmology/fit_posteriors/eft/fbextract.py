"""read the solid curves of Fig.1 of arXiv:2005.14705 (vector figure) and give H1,H2,H3 / LCDM"""
import re,sys,json,numpy as np
s=open(sys.argv[1]).read(); P=[]
for m in re.finditer(r'<path ([^>]*?)/?>',s):
    a=m[1]; d=re.search(r' d="([^"]*)"',' '+a); st=re.search(r'stroke:(rgb\([^)]*\))',a); da='dasharray:none' not in a and 'dasharray' in a; sw=re.search(r'stroke-width:([\d.]*)',a)
    tr=re.search(r'transform="matrix\(([^)]*)\)"',a)
    if not d or not st: continue
    n=np.array(re.findall(r'-?\d+\.?\d*(?:e-?\d+)?',d[1]),float)
    if len(n)<40: continue
    q=n[:len(n)//2*2].reshape(-1,2)
    if tr: t=np.array(re.split('[ ,]+',tr[1].strip()),float); q=np.c_[t[0]*q[:,0]+t[2]*q[:,1]+t[4],t[1]*q[:,0]+t[3]*q[:,1]+t[5]]
    P.append((st[1],da,sw[1] if sw else None,q))
for i,p in enumerate(P): print(i,p[0][:40],p[1],p[2],len(p[3]),p[3].min(0).round(1),p[3].max(0).round(1))
np.save(sys.argv[2],np.array(P,dtype=object),allow_pickle=True)
