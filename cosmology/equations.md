# Aether seesaw: equations used in `class_aether`

Checked term by term between `derive_covariant` (D1) and `derive_action` (D2) with `class_tests/reconcile.py`. Limit c13=0, c14->0, flat space.
Notation: rho_c = rho/(3M^2) (CLASS density units), H = a'/a (conformal), g = 1+3c2/2, D = dlnf0/dlnq, ' = d/dtau, <X> = int q^2 dq f0 X, theta_u = khronon velocity divergence in the gauge used, eps = aE.

## Relics
f0 = massless Fermi-Dirac, T_nu = (4/11)^(1/3)(3.044/3)^(1/4) T_g, m'_i^2 = (delta/2)(mu0^2 + dm31 - {0, dm21, dm31}).

    p=q/a, R=sqrt((delta p/2)^2+m'^2), s=m'^2/(R+delta p/2), E=p-s, v=1+delta s/(2R), w=1-vE/p=s^2(1+delta/2)/(R p)
    rho=a^-4<eps>, P=a^-4<q v>/3, W0=-(1/3)a^-4<D eps w>

## Background

    g H^2 = a^2 sum(rho_c);   H^2-H' = (3/2) a^2 (rho_c+P_c)/g;   sum(Omega_i) = g

## Relic hierarchy (Psi_l(q), each q; w multiplies the aether force)
Synchronous:

    Psi0' = -k v Psi1 + D (h'/6 + w theta_u/3)
    Psi1' = (k v/3)(Psi0-2Psi2)
    Psi2' = (k v/5)(2Psi1-3Psi3) - D (h'/15 + 2eta'/5 + 2 w theta_u/15)
    Psil' = k v/(2l+1) [l Psi_{l-1} - (l+1) Psi_{l+1}]

Newtonian: Psi0: D(-phi'+w theta_u/3); Psi1: -(k eps/3q) D psi; Psi2: -2 D w theta_u/15.
Moments: drho=<eps Psi0>, dP=<q v Psi0>/3, (rho+P)sigma=(2/3)<q v Psi2>, momentum density k<q Psi1> (this enters 0i), energy flux k<eps v Psi1>.
Khronon source: S = 3a^2 (flux-momentum) = -3a^2 k <q w Psi1>/a^4, W = 3a^2 W0.

## Einstein + khronon, synchronous (c14->0)

    00      g H h' + 3 c2 H theta_u = 2k^2 eta + 3a^2 drho                                  = r0
    khronon {c2[k^2+3(H^2-H')]-W} theta_u + (c2 k^2/2) h' = S
    0i      k^2 eta' = (3/2)a^2 (rho+P)theta + (c2/2) k^2 (h'/2+theta_u)
    ij      alpha=(h'+6eta')/2k^2,  alpha' = -2H alpha + eta - (9/2)(a^2/k^2)(rho+P)sigma      (as GR)
    trace   g(h''+2Hh') - 2k^2 eta + 3c2(theta_u'+2H theta_u) = -9a^2 dP                      (not used; residual test)

The first two are solved as a 2x2 system; h'/2+theta_u is computed without cancellation. det<=0 is an error.
Finite c14 (not coded): add c14[theta_u''+2H theta_u'+(H'+H^2)theta_u] to the khronon equation.

## Newtonian

    psi = phi - (9/2)(a^2/k^2)(rho+P)sigma                                                      (as GR)
    F = phi'+H psi:  2k^2 g F - c2 k^2 theta_u = 3a^2 (rho+P)theta
    {c2[k^2+3(H^2-H')]-W} theta_u - 3c2 k^2 F = S

## Stability
c2 > c2_crit = x/(1-3x/2), x = max_z (2/3) W0/(rho+P)_tot (k->0 is the worst case). For B with omega_b=.02237, omega_cdm=.12: 2.4385e-3 at z=266. c2<=c2_crit gives a CosmoError.

## Initial conditions (synchronous, curvature 1; X=k tau, y=om tau, om=a rho_m/sqrt(g rho_r), Rn=rho_nu/rho_r, Rb=rho_b/rho_m)

    dg=dnu=-X^2(1-y/5)/(3g);  db=dc=(3/4)dg;  h=X^2(1-y/5)/(2g)
    eta=1-X^2(15-10g+4gRn)/(12g(15+4gRn))+X^2 y(16g^2Rn^2+100g^2Rn+180gRn-125g+450)/(120g(15+2gRn)(15+4gRn))
    thg=thb=-(kX^3/36g)[1-3y(1-Rn+5Rb)/(20(1-Rn))]
    thnu=kX^3{-(4gRn+8g+15)/(36g(15+4gRn))+y(8g^2Rn^2-40g^2Rn+90gRn+50g+225)/(240g(15+2gRn)(15+4gRn))}
    sgnu=X^2{2/(3(15+4gRn))+y(4gRn-5)/(6(15+2gRn)(15+4gRn))};  F3=4X^3/(21(15+4gRn))
    alpha=(eta+(3/2)g(H/k)^2(d_tot+3H v_tot/k^2))/H for the Newtonian gauge

## Approximations in CLASS
- Tight coupling: kinematic, unchanged; the two second-order schemes that use h'' of GR are refused.
- Photon / massless-nu streaming and massless-nu fluid (class): follow from kinematics and phi=psi inside the horizon; unchanged.
- Relic fluid (synchronous): Psi_0,1,2 are kept for each q; Psi2' = k v Psi1 - 3Psi2/tau - (D/3)(h'/2 + w theta_u).
- Relic streaming (synchronous, with the photon switch): Psi1 = D(h'/2+w theta_u)/(3kv), Psi0 = D[(eta-Hh'/2k^2) eps/(qv) - Hh'/2k^2], Psi2=0. The relic part of S is then linear in h' and theta_u and is moved to the left side of the 2x2 system.
- Newtonian gauge: full relic hierarchy at all times (slow; for tests).

## Definitions
- The relics are never counted as matter: P_m = P_cb, sigma8 = sigma8_cb.
- `Omega_m()` = (rho_b+rho_c+rho_nu-3P_nu)/(g 3M^2H0^2). HMcode/Halofit use Omega_cb and f_nu=0; their internal growth functions are those of GR.
- delta_ncdm in outputs = drho/(3P), theta and shear = (rho+P)theta/(4P), (rho+P)sigma/(4P), because rho_nu crosses zero.
- BBN: H^2 is lower by g, passed to the helium table as dN_eff = -(43/7)(1-1/g).

## Differences between D1 and D2
| item | D1 | D2 | decision |
|---|---|---|---|
| background, hierarchy, Einstein, khronon (c14=0 and c14>0) | | | identical: symbolic, or <=1e-8 on random states |
| c2_crit(B) | 2.438e-3 | 2.449e-3 | both right for their densities; CLASS gives 2.43802e-3 and 2.44901e-3 at the two parameter sets |
| factor (1-c14/2) in the densities | kept | dropped | dropped (1e-7) |
| last multipole | v->1 | v | v |
| F3 initial condition | leading order | + O(y) | leading order, as stock CLASS |
| streaming approximation | warned that it uses GR | form unchanged | D2 right: on/off agree to 4e-6 in C_l, 9e-6 in P(k) |
| relic effect on phi+psi at z=0 | ~2% | 2-3.4% | different baselines, not a conflict |
| Newtonian khronon equation at finite c14 | in `derive_covariant/mini.py` | written, absent from its code | agree symbolically |
| vector modes | not discussed | bound c2>~3-3.4e-3 unless c1 is large | outside the khronon model; not coded |
