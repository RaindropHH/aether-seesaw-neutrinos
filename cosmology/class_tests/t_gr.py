from cmpl import *
p={**COS,**CL}; ur={'N_ur':3.044}; m06={'N_ur':2.0308,'N_ncdm':1,'m_ncdm':.06}
Tn=(4/11)**(1/3)*(3.044/3)**.25; three={'N_ur':0,'N_ncdm':1,'deg_ncdm':3,'T_ncdm':Tn}
m3={**three,'m_ncdm':.05}; m0={**three,'m_ncdm':1e-5}
L=[(REF,{**p,**ur}),(AE,{**p,**ur}),(REF,{**p,**m06}),(AE,{**p,**m06}),(REF,{**p,**m3}),(AE,{**p,**m3}),(REF,{**p,**m0}),
   (AE,{**p,'ae_mprime':'0.'}),(AE,{**p,'ae_mprime':'1e-6','ae_check_stability':'no'}),(AE,{**p,'ae_mprime':'0.','ae_c2':1e-9}),(AE,{**p,'ae_mprime':'1e-5','ae_c2':1e-6}),(AE,{**p,**ur,'ae_c2':1e-10}),
   (REF,{**p,**ur,'gauge':'newtonian'}),(AE,{**p,**ur,'gauge':'newtonian'}),(AE,{**p,**ur,'ae_c2':1e-10,'gauge':'newtonian'}),(REF,{**{k:v for k,v in p.items() if k!='hmcode_version'},'non_linear':'halofit',**m06}),(AE,{**{k:v for k,v in p.items() if k!='hmcode_version'},'non_linear':'halofit',**m06})]
R=run(L,14,7); s=lambda n,i,j: print('%-62s'%n,dif(R[i],R[j]),flush=True)
print('max relative differences; Cl bands l=2-29, 30-2500 (lensed)')
s('massless GR: class_aether vs class_ref',1,0); s('m=0.06 GR: class_aether vs class_ref',3,2); s('3x0.05 eV (closure of the ncdm path)',5,4); s('halofit m=.06',16,15); s('massless GR Newtonian: aether vs ref',13,12)
s('relic code m\'=0, c2=0 vs ref ur 3.044',7,0); s('relic code m\'=0, c2=0 vs ref ncdm massless',7,6); s('   (ref ncdm massless vs ref ur)',6,0)
s('relic code m\'=1e-6 eV, c2=0 vs m\'=0',8,7); s('relic m\'=0,c2=1e-9 (new Einstein solver) vs c2=0',9,7); s('relic m\'=1e-5,c2=1e-6 vs m\'=0,c2=0',10,7); s('ur, c2=1e-10 vs GR',11,1); s('Newtonian ur, c2=1e-10 vs GR Newt.',14,13)
for r in R: print('%.1f'%r['time'],end=' ')
print('\n--- with the "fit" precision settings')
q={**p,**FIT}; L=[(REF,{**q,**ur}),(AE,{**q,**ur}),(AE,{**q,'ae_mprime':'0.'}),(AE,{**q,'ae_mprime':'0.','l_max_ncdm':35}),(AE,{**q,**ur,'evolver':1}),(REF,{**q,**ur,'evolver':1}),(AE,{**q,**ur,'gauge':'newtonian'})]
R=run(L,14,7); s('massless: aether vs ref',1,0); s('relic code m\'=0 vs ur',2,0); s('same, l_max_ncdm=35',3,0); s('ndf15 vs rk (both ref)',5,0); s('ndf15 aether vs ref',4,5); s('Newtonian vs synchronous, GR',6,1)
