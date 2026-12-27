"""Published SM inputs at the top mass, replacing the values 'from memory' in gravity_leakage/calc_hidden/rge.py.
old : the numbers in the paper's script.
BUT : Buttazzo et al. 1307.3536, Sec. 3 interpolation formulas for the MSbar couplings at mu=M_t (g_Y,g2,g3,y_t), at PDG 2026 inputs
      (m_t=172.60 direct average, m_W=80.3625, alpha_s=0.1180); y_b, y_tau from Huang-Zhou.
HZ  : Huang & Zhou 2009.04851, tables of running parameters in the full SM at mu=173.1 GeV (PDG 2020 inputs);
      y_f = sqrt2 m_f(mu)/246 GeV is their definition."""
import numpy as np
PDG=dict(mt=172.60,mw=80.3625,mh=125.20,a=.1180)
def buttazzo(mt,mw,mh,a):
    dt,dw,da=mt-173.34,(mw-80.384)/.014,(a-.1184)/.0007
    return dict(g1=np.sqrt(5/3)*(.35830+.00011*dt-.00020*dw),g2=.64779+.00004*dt+.00011*dw,g3=1.1666+.00314*da-.00046*dt,yt=.93690+.00556*dt-.00042*da)
y=lambda m:np.sqrt(2)*m/246.
HZm={173.1:(161.98,2.702,1.73850),1e5:(123.77,1.908,1.78412),1e8:(102.49,1.502,1.77852),1e12:(85.07,1.194,1.73194)}
HZg={173.1:(.358545,.64765,1.1618),1e5:(.372179,.61644,.8711),1e8:(.388806,.58690,.7182),1e12:(.414821,.55325,.6017)}
hz=lambda mu:[np.sqrt(5/3)*HZg[mu][0],HZg[mu][1],HZg[mu][2]]+[y(m) for m in HZm[mu]]
b=buttazzo(**PDG); B0=buttazzo(173.34,80.384,125.15,.1184)
SETS={'old':[.4626,.6478,1.1666,.937,.0155,.0100],'BUT':[b['g1'],b['g2'],b['g3'],b['yt']]+hz(173.1)[4:],'HZ':hz(173.1)}
MU0={'old':173.,'BUT':172.60,'HZ':173.1}
if __name__=='__main__':
    print('                        g1       g2       g3       yt       yb       ytau')
    f=lambda v:' '.join('%.5f '%x for x in v)
    print('from memory (old)    ',f(SETS['old'])); print('Buttazzo central pt  ',f([B0[k] for k in ('g1','g2','g3','yt')]))
    print('BUT at PDG 2026      ',f(SETS['BUT'])); print('Huang-Zhou at 173.1  ',f(SETS['HZ']))
