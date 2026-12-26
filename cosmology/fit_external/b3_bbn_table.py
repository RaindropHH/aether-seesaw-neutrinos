import json,numpy as np
J=[json.loads(l) for l in open('out/b2_bbn.jsonl')]; G={(j['c2'],j['wb'],j['dN'],j['nacre']):j['res'] for j in J}
OY=(.2458,.0013); OD=(2.513,.028); TY=.0002; TD={0:.037,1:.10}   # obs: LBT Yp V 2601.22239 eqs 1,2. D/H theory errors: PRIMAT-like 1.5% ; NACRE-like 4%: ASSUMED round values
print('columns: c2 wb rates | N_eff Yp(BBN) 1e5 D/H | shift dYp, d(D/H) vs c2=0 same wb | scaling law 2601.22239 (Yp~G^.363, D~G^.989) | (Yp-obs)/sig  (D-obs)/sig(obs+th)')
O=[]
for n in (0,1):
    for w in (.02229,.02226,.02237):
        z=G[(0.,w,0.,n)]
        for c in (0.,2.47e-3,3.09e-3,5e-3):
            r=G[(c,w,0.,n)]; g=1+1.5*c; s=(z[4]*(g**-.363-1),z[5]*(g**-.989-1)); py=(r[4]-OY[0])/np.hypot(OY[1],TY); pd=(r[5]-OD[0])/np.hypot(OD[1],TD[n]); O.append(dict(c2=c,wb=w,rates='nacre' if n else 'primat',Neff=r[0],Yp=r[4],DH=r[5],dYp=r[4]-z[4],dDH=r[5]-z[5],scal=s,pull=(py,pd)))
            print('%.2e %.5f %-6s | %.4f %.5f %.4f | %+.2e %+.4f | %+.2e %+.4f | %+.2f %+.2f   chi2 %.2f'%(c,w,'nacre' if n else 'primat',r[0],r[4],r[5],r[4]-z[4],r[5]-z[5],*s,py,pd,py*py+pd*pd))
for k in ((0.,.02229,.2,0),(0.,.02229,-.2,0),(.05,.02229,0.,0),(.095,.02229,0.,0)):
    r=G[k]; z=G[(0.,.02229,0.,0)]; print(k,'Neff %.4f Yp %.5f D/H %.4f  dYp %+.5f'%(r[0],r[4],r[5],r[4]-z[4]))
z=G[(0.,.02229,0.,0)]; r=G[(5e-3,.02229,0.,0)]; q=(G[(0.,.02229,.2,0)][4]-G[(0.,.02229,-.2,0)][4])/.4; print('dYp/dNeff=%.5f ; dNeff-equivalent of c2=5e-3 from Yp: %.4f ; 43/7(1-1/g) = %.4f'%(q,(r[4]-z[4])/q,-43/7*(1-1/1.0075)))
# BBN-only limit on c2 from Yp alone at fixed wb (linear)
s=(r[4]-z[4])/5e-3; print('Yp only, fixed omega_b: c2 = %.4f +- %.4f ; 95%% upper limit ~ %.3f'%((OY[0]-z[4])/s,abs(OY[1]/s),(OY[0]-z[4])/s+1.645*abs(OY[1]/s)))
json.dump(O,open('out/b3_bbn.json','w'),indent=1)
