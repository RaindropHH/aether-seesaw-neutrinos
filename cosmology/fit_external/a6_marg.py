from a5_wkb import *
for b in 'BA':
    TB[b]=table(b); cc=c2crit(BF['wb'],BF['wc'],.1 if b=='B' else 0.,N_ncdm=1 if b=='B' else 3)
    for c2 in (cc*1.0001,cc*1.25,5e-3):
        g=1+1.5*c2; v=[((KW0+KD[0]-c2*X/g)/(H*H/g),x) for x,(H,X,KW0,KD) in zip(xs,TB[b])]; m=max(v); print(b,'c2=%.4e: c1 for no local instability at any k>nH: n=1 %.2e, n=3 %.2e, n=10 %.2e (set at z=%.0f)'%(c2,max(m[0],0),max(m[0],0)/9,max(m[0],0)/100,np.exp(-m[1])-1))
