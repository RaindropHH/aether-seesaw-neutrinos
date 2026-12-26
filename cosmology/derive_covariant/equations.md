# Linear cosmology of the aether seesaw: covariant derivation

Conventions: signature (-+++), conformal time, `' = d/dtau`, `calH = a'/a`, `H = calH/a`, `Hdot` = cosmic-time derivative of H (negative). Ma-Bertschinger (MB) definitions of h, eta, phi, psi, theta, sigma. M = bare reduced Planck mass in the action, c13 = 0, `c = 1 + 3 c2/2`. p = physical momentum, q = a p, e(p) = E_-(p), `e_p = de/dp`. `Int = 2/(2pi)^3 4pi int p^2 dp` summed over channels (nu + nubar).

Code units: `rho_hat = rho/(3M^2)`, so `a^2 rho/M^2 = 3 a^2 rho_hat`. If densities are defined with Newton's constant (CLASS), `rho_hat = rho_class (1 - c14/2)`, because G_N = G/(1-c14/2).

## 0. Covariant set-up
Action: S = (M^2/2) int sqrt(-g) [R - c2 (D.u)^2 + c14 a_mu a^mu] + S_matter[g] + S_nu[g,u], a_mu = u.D u_mu, u_mu u^mu = -1. (c1 = -c3 drops out for scalar modes; checked.) Khronon and aether forms agree for scalar modes with k != 0.

Relics: point particles with constraint `omega = e(q)`, `omega = -u.p`, `q_mu = p_mu - omega u_mu`. H(x,p_i,t) = -p_0 solves the constraint and S_nu = int f (p.xdot - H). With n = q_mu/q, dP = d^3q-measure in the aether frame:

    T_{mu nu} = int dP f [ omega u_mu u_nu + u_mu q_nu + u_nu q_mu + e_p q n_mu n_nu ]      (metric variation at fixed khronon)
    force on u:  dS_nu/du_mu = -(Q - F)^mu ,  Q^mu = int f q^mu (momentum density),  F^mu = int f omega e_p n^mu (energy flux)

T is symmetric, and its momentum density is Q, NOT the energy flux F. T_nu alone is not conserved. T_nu + T_aether is.

    T^{aether}: rho = -(M^2 c2/2) K^2 + M^2 c14 D_i a^i ;  momentum density = -M^2 c2 D_i K ;  P = M^2 c2 (u.D K + K^2/2) ;  no anisotropic stress;  K = D.u
    khronon:    M^2 c14 (d/dt + 2H) a_i(phys) = M^2 c2 D_i K - (Q - F)_i

For c14 -> 0: M^2 c2 D_i K = Q - F. In the aether frame the total 0i source of relics + aether is then Q - (Q - F) = F.

**Definition used everywhere:** `G(p) = p - e e_p`. It is the coefficient in `dE = G n.v` for an aether moving with velocity v. G -> m' for m' << p << m'/delta (exactly G = m'(1+delta/2) - p(delta+delta^2/4) at p << m'/delta), and G -> 2 m'^4/(delta^3 p^3) for p >> m'/delta. For ordinary massless particles G = 0.
Stable numerics with R = sqrt((delta p/2)^2 + m'^2), s = m'^2/(delta p/2 + R): e = p - s, e_p = 1 + delta s/(2R), G = s - e delta s/(2R).

## 1. Background
    rho_nu = Int f0 e        P_nu = (1/3) Int f0 p e_p        rho_nu + P_nu = -(1/3) Int p e f0_p
    3 M^2 c H^2 = rho_tot    -2 M^2 c Hdot = rho_tot + P_tot      (rho_tot excludes the aether; includes Lambda)
G_cosmo = G/(1+3c2/2), G_N = G/(1-c14/2): the signs quoted in the task are confirmed. Closure: sum rho_hat_i = c H0^2.

    W = -(1/3) Int G e (df0/dp) = -(1/3) Int f0 e (G/p) dlnf0/dlnq = -Int f0 <d^2E/dv^2>     (equals the paper's W)

## 2. Relic Boltzmann hierarchy: f = f0(q)(1+Psi), momentum q in the MB tetrad (canonical momentum), mu = k.n
Synchronous (theta_u = i k^j v_j, u_i = a v_i, CDM at rest):

    Psi' + i k mu e_p Psi + (dlnf0/dlnq) [ eta' - (h'+6eta')/2 mu^2 - (G/p) mu^2 theta_u ] = 0
    Psi0' = -k e_p Psi1 + dlnf0/dlnq [ h'/6 + (G/p) theta_u/3 ]
    Psi1' = (k e_p/3)(Psi0 - 2 Psi2)
    Psi2' = (k e_p/5)(2 Psi1 - 3 Psi3) - dlnf0/dlnq [ h'/15 + 2eta'/5 + (2/15)(G/p) theta_u ]
    Psil' = k e_p/(2l+1) [ l Psi_{l-1} - (l+1) Psi_{l+1} ]
Newtonian:

    Psi' + i k mu e_p Psi + (dlnf0/dlnq) [ phi' - i k mu psi e/p - (G/p) mu^2 theta_u ] = 0
    Psi0' = -k e_p Psi1 - dlnf0/dlnq [ phi' - (G/p) theta_u/3 ]
    Psi1' = (k e_p/3)(Psi0 - 2 Psi2) - dlnf0/dlnq (k/3)(e/p) psi
    Psi2' = (k e_p/5)(2 Psi1 - 3 Psi3) - dlnf0/dlnq (2/15)(G/p) theta_u
e may be negative; e_p is in (1, 1+delta/2]. Truncation: MB form with e_p -> 1.
**Dropping the G term (plain CLASS ncdm with a changed epsilon) is wrong and gauge dependent.** It pins u to the CDM frame and shifts phi+psi by up to 2% at z=0.

## 3. Moments
    drho = Int f0 e Psi0      dP = (1/3) Int f0 p e_p Psi0      (rho+P)sigma = (2/3) Int f0 p e_p Psi2
    (rho+P)theta = k Int f0 p Psi1          <- canonical MOMENTUM density; this is T^0_i, use it in every 0i equation
    S1 = Int f0 G Psi1                      <- momentum density minus energy flux at fixed tetrad; enters the khronon equation only
drho and dP have no term linear in theta_u. Exact moment equations (synchronous):

    drho' + 3calH(drho+dP) + (rho+P)h'/2 + (rho+P)theta = k S1 - W theta_u        (exchange with the aether)
    [(rho+P)theta]' + 4calH (rho+P)theta = k^2 (dP - (rho+P)sigma)                (no force at linear order)

## 4. Khronon equation. Z = a dK
    synchronous Z = theta_u + h'/2 ,         A = theta_u' + calH theta_u
    Newtonian   Z = theta_u - 3phi' - 3calH psi ,  A = theta_u' + calH theta_u - k^2 psi

    c14 (A' + calH A) = -c2 [ k^2 Z + 3 a^2 |Hdot| theta_u ] + (a^2/M^2)( W theta_u - k S1 )

c14 -> 0 (elliptic constraint, use this):

    [ k^2 + 3a^2|Hdot| - a^2 W/(c2 M^2) ] theta_u = -k^2 (Z - theta_u) - a^2 k S1/(c2 M^2)
k -> 0 with Psi = 0: c14[v'' + 3Hv' + (2H^2+Hdot)v] = [3c2 Hdot + W/M^2] v in cosmic time. This is the paper's Eq. (tilteom).

## 5. Einstein equations (sum over matter includes relics; aether terms written out)
Synchronous:

    k^2 eta - calH h'/2 = -(a^2/2M^2) sum drho + (3c2/2) calH Z - (c14/2) A
    k^2 eta' = (a^2/2M^2) sum (rho+P)theta + (c2/2) k^2 Z
    h'' + 2calH h' - 2k^2 eta = -(3a^2/M^2) sum dP - 3 c2 (Z' + 2 calH Z)
    h'' + 6eta'' + 2calH(h'+6eta') - 2k^2 eta = -(3a^2/M^2) sum (rho+P)sigma        (no aether term)
Newtonian:

    k^2 phi + 3calH Y = -(a^2/2M^2) sum drho + (3c2/2) calH Z - (c14/2) A ,     Y = phi' + calH psi
    k^2 Y = (a^2/2M^2) sum (rho+P)theta + (c2/2) k^2 Z
    phi'' + calH(psi'+2phi') + (2calH'+calH^2)psi + k^2(phi-psi)/3 = (a^2/2M^2) sum dP + (c2/2)[ Z' + 2calH Z - 3a^2 Hdot psi ]
    k^2(phi-psi) = (3a^2/2M^2) sum (rho+P)sigma
Comoving Poisson: k^2 phi = -(a^2/2M^2) sum[ drho + 3calH(rho+P)theta/k^2 ] - (c14/2)A. All c2 terms cancel, so growth feels G_N while H feels G_cosmo.

**Algebraic solution for a synchronous code (c14 -> 0), X = h'/2, E = k^2 eta + (a^2/2M^2) sum drho, B = -a^2 k S1/(c2 M^2), D = k^2 + 3a^2|Hdot| - a^2 W/(c2 M^2):**

    det = calH [ c D - (3c2/2) k^2 ]
    X = [ E D - (3c2/2) calH B ] / det ,    theta_u = [ c calH B - k^2 E ] / det
Then eta' from 0i. Then alpha = (h'+6eta')/2k^2, alpha' = eta - 2calH alpha - [9a^2/(2k^2)] sum (rho_hat+P_hat)sigma, which is unchanged from GR. If h'' is needed, get it from 2k^2 alpha' - 6 eta'' or differentiate X; do not use the GR trace equation.

Gauge map: alpha = (h'+6eta')/2k^2, phi = eta - calH alpha, psi = alpha' + calH alpha, theta_N = theta_S + k^2 alpha (u included), s_N = s_S + alpha s', Psi_N = Psi_S + dlnf0/dlnq (calH + i k mu e/p) alpha, i.e. Psi0 += calH alpha dlnf0, Psi1 -= (k alpha e/3p) dlnf0. S1 k - W theta_u is invariant.

## 6. Adiabatic initial conditions (synchronous, zeta = 1, eta(0) = 1)
R = rho_nu/(rho_gamma+rho_nu), Rb = rho_b/rho_m, x = k tau, w = om tau, om = a rho_m/sqrt(3M^2 c rho_r) (= H0 Omega_m/sqrt(c Omega_r)), D1 = 15+4Rc, D2 = 15+2Rc. Early on p >> m'/delta, so W, S1 -> 0 and relics are massless-like.

    h        = x^2/(2c) (1 - w/5)
    eta      = 1 - x^2 (15 - 10c + 4Rc)/(12 c D1) + x^2 w (16R^2c^2 + 100Rc^2 + 180Rc - 125c + 450)/(120 c D1 D2)
    delta_g  = delta_nu = -x^2/(3c) (1 - w/5),   delta_c = delta_b = (3/4) delta_g
    theta_g  = theta_b = -(k x^3/36c) [ 1 - (3/20) w (1-R+5Rb)/(1-R) ]
    theta_nu = -k x^3 (15 + 8c + 4Rc)/(36 c D1) + k x^3 w (8R^2c^2 - 40Rc^2 + 90Rc + 50c + 225)/(240 c D1 D2)
    sigma_nu = 2x^2/(3 D1) + x^2 w (4Rc-5)/(6 D1 D2)
    F_3      = 4x^3/(21 D1)
    theta_u  = -(k x^3/12c)(1 - 11w/20)
    Psi0 = -(delta_nu/4) dlnf0,  Psi1 = -(theta_nu/3k) dlnf0,  Psi2 = -(sigma_nu/2) dlnf0,  Psi3 = -(F_3/4) dlnf0
c = 1 gives the CLASS/MB series. For c14 != 0 the same mode is regular; the extra spin-0 modes decay and are set to zero.

## 7. Stability
Freeze the relics (fast modes, rate >> H) and eliminate gravity with the 00 equation:

    c14 theta_u'' ~ -c2 [ k^2/c + 3a^2|Hdot| - a^2 W/(c2 M^2) ] theta_u
Metric back-reaction only rescales k^2 -> k^2/(1+3c2/2). The k^2 term is stabilising. So k -> 0 is the worst case and the homogeneous-tilt bound is unchanged:

    c2_crit = x/(1 - 3x/2),   x = max_z (2/3) W/(rho+P)_tot         (depends only on physical densities)
For c2 < c2_crit and c14 -> 0 the elliptic operator has a zero at some k, z; a code must reject such points. Numbers: critk.out.

## 8. Lensing and ISW
The Weyl source is phi + psi with the usual definitions and slip (no aether slip at c13 = 0). phi = eta - calH alpha, psi = phi - [9a^2/(2k^2)] sum (rho_hat+P_hat) sigma.

## 9. Numbers from the checks (h=0.677, omega_b=0.0224, omega_c=0.12, benchmark B unless stated)
- c2_crit(k->0) = 2.438e-3 at z=267 (A: 2.764e-4 at z=53). B at finite k: 2.432e-3 (k=H0), 2.33e-3 (1e-3/Mpc), 1.87e-3 (3e-3), 8.7e-4 (1e-2), 2.8e-5 (0.1). B moves to 2.52e-3 at omega_c=0.115 and 2.36e-3 at 0.125; it does not depend on h.
- c2 = 0.8 c2_crit, k=1e-3/Mpc: measured growth exponents 22 (c14=1e-5) and 64 (c14=1e-6), against 19 and 60 from Section 7. The rate scales as 1/sqrt(c14).
- c2 = 1.0001 to 1.5 c2_crit: no runaway for adiabatic data. Peak theta_u (Newtonian gauge) rises by at most 3.1x, near k=1e-3/Mpc. Relic isocurvature data at k=1e-4/Mpc do see a large response (theta_u/k up 1e3 times at 1.001 c2_crit), but phi+psi changes by only about 1%.
- c14=2e-7 against c14=0: phi+psi differs by < 4e-6.

## Files
check1_action.py (brute-force action), check2_nu.py (relic sector), check3_bianchi.py (Bianchi, gauge map), check4_ic.py (series), mini.py (reference solver; xe.npz is its x_e table), conv.py, gr_camb.py, tests.py, extra.py, randic.py, critk.py, invcheck.py (numerical checks, outputs in *.out).
