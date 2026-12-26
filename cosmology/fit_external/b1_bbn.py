"""BBN with H^2 -> H^2/g, g=1+3c2/2 (G_cosmo/G_N, c14->0). PRyMordial (arXiv:2307.07061), full network, both nuclear-rate sets. usage: b1_bbn.py c2 omega_b dNeff nacre(0/1)"""
import sys,os,json; R=os.path.dirname(os.path.abspath(__file__)); os.chdir(R+'/ext/PRyMordial'); sys.path.insert(0,os.getcwd())
c2,wb,dn,nac=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4])
import PRyM.PRyM_init as I; I.numba_flag=False; I.tau_n=878.3; I.Mpl=I.Mpl*(1+1.5*c2)**.5; I.Omegabh2=wb; I.eta0b=I.Omegabh2_to_eta0b*wb
if nac: I.nacreii_flag=True; I.ReloadKeyRates()
if dn: I.DeltaNeff=dn
import PRyM.PRyM_main as M; r=M.PRyMclass().PRyMresults(); print(json.dumps(dict(c2=c2,wb=wb,dN=dn,nacre=nac,res=[float(x) for x in r])))
