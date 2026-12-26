import json,numpy as np
O={tuple(a):b for a,b in json.load(open('out/a3_scan.json'))}
for b in 'BA':
    for c2 in sorted({j[1] for j in O if j[0]==b}):
        KS=sorted({j[2] for j in O if j[0]==b and j[1]==c2}); C1=sorted({j[3] for j in O if j[0]==b and j[1]==c2 and j[3]<.5})
        print('\n%s c2=%.4e : ln[max growth of the relic vortical norm / same with frozen aether]; rows c1, columns k='%(b,c2),KS)
        for c1 in C1: print('  c1=%-7g'%c1,' '.join('%7s'%('%.2f'%np.log(O[(b,c2,k,c1,0.,'boost')][0]/O[(b,c2,k,1.,0.,'boost')][0]) if (b,c2,k,c1,0.,'boost') in O else '.') for k in KS))
