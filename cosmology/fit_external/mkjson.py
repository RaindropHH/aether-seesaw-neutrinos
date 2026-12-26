import json
o=dict(vector=json.load(open('out/a5_wkb.json')),vector_bounds={'B':dict(khronon=2.4698e-3,c1_to_0=3.480e-3),'A':dict(khronon=2.8028e-4,c1_to_0=3.583e-4)},bbn=json.load(open('out/b3_bbn.json')),growth=json.load(open('out/c1_growth.json')),S8_extrapolated=json.load(open('out/c3_eff.json')),chi2_bestfit_only=json.load(open('out/c2_chi2.json')),chi2_with_cmb_spread=json.load(open('out/c4_refit.json')),ppn=dict(alpha1='-4 c14',alpha2='-c14 (c2 - c14 (1+2 c2))/(c2 (2-c14))'))
json.dump(o,open('results.json','w'),indent=1)
