# Linear scalar equations: aether-seesaw relics + khronometric gravity (unitary-gauge action method)

Status tags: [S] checked symbolically (`check_symbolic.py`, `check_kinetic.py`, `check_ic.py`), [N] checked numerically (`aboltz.py` + `check_*.py`, `stab_*.py`), [A] argued, not checked by code.

## 0. Conventions
- Signature (-+++), conformal time tau, ' = d/dtau, H = a'/a (conformal). M^2 = 1/(8 pi G), G = bare constant in the action. With CLASS densities rho_c = rho/(3M^2), replace a^2 X/M^2 -> 3 a^2 X_c.
- c = c2 = lambda-1, g = 1 + 3 c2/2, c13 = 0.
- S = (M^2/2) Int N sqrt(gam) [K_ij K^ij - (1+c2) K^2 + R3 + c14 a_i a^i - 2 Lambda] + S_matter + S_relic, u = unit normal of the slices T = const.
- ds^2 = -N^2 dt^2 + gam_ij (dx^i + N^i dt)(dx^j + N^j dt).  With this sign of N^i the relic Hamiltonian is **H = N E(p_ph) - N^i p_i**, p_ph = sqrt(gam^ij p_i p_j) (p_i = canonical momentum).
- Synchronous (CDM frame) h, eta and Newtonian phi, psi as in Ma-Bertschinger. Khronon T = tau + chi, u_i = -a d_i chi, **theta_u = k^2 chi** (same sign/definition as a fluid theta).
- "Q" = total momentum density: for ordinary matter (rho+P) theta.

## 1. Relic one-particle functions (per channel, m = m'_i, p = q/a)
    R = sqrt((delta p/2)^2 + m^2),  s = m^2/(R + delta p/2)          (no cancellation)
    E = p - s ,   v = dE/dp = 1 + delta s/(2R) ,   eps = a E ,
    w = 1 - v E/p = s^2 (1+delta/2)/(R p)  >= 0                        [S, 1e-14]
w measures "momentum density != energy flux". w -> m/p for p << m/delta, w -> 2 m^4/(delta^3 p^4) for p >> m/delta; w=0 if m=0. (For an ordinary massive particle v E = p, so w = 0: standard ncdm has w=0 identically.)

## 2. Background
f0(q) = 1/(e^{q/T_nu0}+1), T_nu0 = (4/11)^(1/3) (3.044/3)^(1/4) T_g; g_s = 2 per channel (nu+nubar). <X> = a^-4 (g_s/(2pi)^3) Int 4 pi q^2 dq f0 X.

    rho_nu = <eps> ,  P_nu = <q v>/3 ,  rho_nu + P_nu = <eps + q v/3> ,  rho_nu' = -3H(rho_nu+P_nu)
    W0 = -(1/3) a^-4 (g_s/(2pi)^3) Int 4 pi q^2 dq (df0/dln q) eps w         (the paper's W)
    3 M^2 g H^2 = a^2 rho_tot          i.e. H = a sqrt(sum rho_c / g),  G_cosmo = G/(1+3c2/2)
    H' - H^2 = -a^2 (rho+P)_tot/(2 M^2 g)
E < 0 is allowed: rho_nu is a massless density minus sum(m') n at late times. Closure: sum Omega_i(incl. Lambda) = g, not 1, if Omega_i = rho_c,i/H0^2.
Static limit: G_N = G/(1-c14/2). For c14 <= 2e-7, G = G_N(lab) to 1e-7, so densities convert with the usual G and only the factor g is new.

## 3. Collisionless hierarchy, f = f0 (1+Psi), D = dln f0/dln q
Psi is defined at fixed momentum projected on the observers of the gauge used (canonical p_i), NOT on the aether frame. Then theta_u' never appears and **every effect of delta u is multiplied by w**.

General gauge (metric A,B,C,E: g00=-a^2(1+2A), g0i=a^2 d_iB, gij=a^2[(1+2C)dij+2 d_id_jE], sig = E'-B):

    Psi' + i k mu v Psi = D [ C' - k^2 mu^2 sig + i k mu (eps/q) A + mu^2 w theta_u ]        [S]

Synchronous:

    Psi0' = -k v Psi1 + D ( h'/6 + w theta_u/3 )
    Psi1' = (k v/3)(Psi0 - 2 Psi2)
    Psi2' = (k v/5)(2 Psi1 - 3 Psi3) - D ( h'/15 + 2 eta'/5 + 2 w theta_u/15 )
    Psil' = (k v/(2l+1)) [ l Psi_{l-1} - (l+1) Psi_{l+1} ] ;  truncation Psi_{L+1} = (2L+1)/(k v tau) Psi_L - Psi_{L-1}

Newtonian: same with
    Psi0' = -k v Psi1 + D ( -phi' + w theta_u/3 ),  Psi1' = (k v/3)(Psi0-2Psi2) - (k eps/(3q)) D psi,  Psi2' source = -2 D w theta_u/15.
In CLASS notation: replace q/eps -> v everywhere, eps/q stays in the psi term, and add the w theta_u pieces. (metric_continuity -> h'/2 + w theta_u, metric_shear -> (h'+6eta')/2 + w theta_u, q by q.)
Relation to aether-frame Psi_u: Psi_u = Psi - D[(eps/q) i k mu chi + H chi].

## 4. Moments and which one sources what
    delta rho = <eps Psi0>,  delta P = <q v Psi0>/3,  (rho+P) sigma = (2/3)<q v Psi2>
    MOMENTUM density  Mom  = k <q Psi1>          -> the ONLY quantity in the 0i Einstein equation (Q)
    ENERGY flux       Flux = k <eps v Psi1>      -> appears in the relic energy continuity equation and in the khronon equation
Relic conservation laws in synchronous gauge:
    delta rho' = -3H(delta rho+delta P) - (rho+P) h'/2 - Mom - Rel ,     Rel = (Flux - Mom) + W0 theta_u
    Mom' = -4H Mom + k^2 [delta P - (rho+P) sigma]                        (no extra force)
Why momentum density: dS_relic/dN^i = +sqrt(gam) J_i with J_i = Int p_i f, and spatial diffeomorphisms remain a symmetry in unitary gauge. The mismatch Rel is absorbed by the khronon equation. If Flux were put in the 0i equation the system would be inconsistent.

## 5. Einstein equations, synchronous gauge (sums over all matter; relics with Sec. 4 moments)
    00:        k^2 eta - (g/2) H h'  = -(a^2/2M^2) delta rho + (3/2) c2 H theta_u - (c14/2)(theta_u' + H theta_u)
    0i:        2 k^2 eta' - c2 k^2 (h'/2 + theta_u) = (a^2/M^2) Q ,         Q = sum (rho+P)theta + Mom_relic
    trace:     g (h'' + 2H h') - 2k^2 eta + 3 c2 (theta_u' + 2H theta_u) = -3 (a^2/M^2) delta P
    traceless: h'' + 6 eta'' + 2H(h' + 6 eta') - 2 k^2 eta = -3 (a^2/M^2) (rho+P) sigma        (GR form, no u)
All [S], derived from the exact plane-symmetric Euler-Lagrange equations.

Newtonian gauge (F = phi' + H psi):
    00:        2k^2 phi + 6 g H F - 3 c2 H theta_u - c14 (k^2 psi - theta_u' - H theta_u) = -(a^2/M^2) delta rho
    0i:        k^2 (2 g F - c2 theta_u) = (a^2/M^2) Q
    traceless: phi - psi = (3/2)(a^2/M^2)(rho+P) sigma/k^2

## 6. Khronon (aether) equation with relic source
Gauge-invariant (unitary) form:  k^2 [ c2 a deltaK_u - c14 (A_u' + H A_u) ] = (a^2/M^2) Rel.

Synchronous:
    c14 [theta_u'' + 2H theta_u' + (H'+H^2) theta_u] + c2 [k^2 + 3(H^2-H')] theta_u + c2 k^2 h'/2 = (a^2/M^2) [ (Flux - Mom) + W0 theta_u ]
Newtonian:
    c14 [theta_u'' + 2H theta_u' + (H'+H^2) theta_u - k^2(psi'+H psi)] + c2 [k^2 + 3(H^2-H')] theta_u - 3 c2 k^2 F = same right side
It is not independent: d(00)/dtau + H(00) - H(trace) + (0i) = -(khronon) [S]. k->0 gives the paper's Eq. (tilteom) with W = W0 [N, 1e-13].

### c14 -> 0 (recommended): theta_u is algebraic. Solve 00 + khronon as a 2x2 system each step
    Dk = c2 [k^2 + 3(H^2-H')] - (a^2/M^2) W0 ;  r0 = 2k^2 eta + (a^2/M^2) delta rho ;  s0 = (a^2/M^2)(Flux-Mom)
    det = g H Dk - (3/2) c2^2 k^2 H
    theta_u = [ g H s0 - (c2 k^2/2) r0 ]/det
    h'      = [ Dk r0 - 3 c2 H s0 ]/det
    eta'    = (a^2/M^2) Q/(2k^2) + (c2/2)(h'/2 + theta_u)
det = g H D_eff, D_eff = c2[k^2/g + 3(H^2-H')] - (a^2/M^2) W0. **det must be > 0 at all times for every k**; reject the parameter point otherwise.
alpha = (h'+6eta')/(2k^2), alpha' = eta - 2H alpha - (3/2)(a^2/M^2)(rho+P)sigma/k^2 (CLASS formula unchanged).
h'' (CLASS h_prime_prime, used in second-order TCA) must come from the modified trace equation, which needs theta_u'. Simplest: use a TCA scheme without h'', or note that for k >> H theta_u -> -h'/2 and the trace equation returns to the GR form.
CLASS rsa for photons/ur keeps its form for k >> H for the same reason [A]. Switch off ncdm fluid approximation. Keep the relic hierarchy on.

Sub-horizon limit: theta_u -> -h'/2, all c2 terms cancel in 00 and 0i: metric sourced with G_N, while the background uses G_cosmo.

## 7. Adiabatic initial conditions (radiation era, khronon and G_cosmo included, w->0, c14->0) [S]
x = k tau, y = omega tau, **omega = a rho_m/sqrt(g rho_r)** (CLASS densities; note the extra 1/sqrt(g)), a = sqrt(rho_r0/g) tau (1+y/4), Rn = rho_nu/rho_r, Rb = rho_b/rho_m, curvature = 1:
    h        = x^2/(2g) (1 - y/5)
    eta      = 1 + x^2 { -(15-10g+4gRn)/(12g(15+4gRn)) + y (16g^2Rn^2+100g^2Rn+180gRn-125g+450)/(120g(15+2gRn)(15+4gRn)) }
    delta_g = delta_nu = -(2/3) h ,  delta_c = delta_b = -h/2
    theta_g = theta_b = -(k x^3/(36g)) [ 1 - 3y(1-Rn+5Rb)/(20(1-Rn)) ]
    theta_nu = k x^3 { -(4gRn+8g+15)/(36g(15+4gRn)) + y (8g^2Rn^2-40g^2Rn+90gRn+50g+225)/(240g(15+2gRn)(15+4gRn)) }
    sigma_nu = x^2 { 2/(3(15+4gRn)) + y (4gRn-5)/(6(15+2gRn)(15+4gRn)) }
    F3_nu    = x^3 { 4/(21(15+4gRn)) + y (4gRn-5)/(28(15+2gRn)(15+4gRn)) }
    theta_u  = -(k x^3/(12g)) (1 - 11y/20)         (needed only if c14>0; theta_u' = 3 theta_u/tau at leading order)
    relics: Psi0 = -(delta_nu/4) D, Psi1 = -(eps/(3qk)) theta_nu D, Psi2 = -(sigma_nu/2) D, Psi3 = -(F3_nu/4) D
g=1 reproduces the CLASS/MB formulas including the omega tau terms. The other khronon solution at c14>0 is a damped fast oscillation ~ tau^{-1/2 +- i sqrt(6c2/c14)}.

## 8. Stability
Fast mode (rate >> H,k; Psi frozen, metric responds): c14 (theta_u''+...) = -D_eff theta_u.  The metric back-reaction only changes k^2 -> k^2/g (spin-0 speed^2 = c2/(c14 g) for c14<<1, the known result).
    stable for all k  <=>  c2 > max_z (a^2/M^2) W0/[3(H^2-H') + k^2/g]  -> worst case k -> 0, so the homogeneous bound is the binding one.
Fiducial (h=.68, wb=.0223, wc=.1194), c2_crit [1e-3]: B: k=0: 2.449 (z=264); k=1e-3/Mpc: 2.343; 5e-3: 1.471; 1e-2: 0.867. A: k=0: 0.278 (z=54).
The value moves with cosmology (B: 2.52 at wc=.115, 2.36 at wc=.125), so apply det>0 per parameter point, not a fixed number.
Below critical, c14=2e-7: total e-folds 83/49/0 (k=2e-4/1e-3/5e-3) at c2=0.9 crit, 24/0/0 at 0.97 crit; scales as c14^-1/2.
Near critical (c2=1.0002 crit) theta_u/(h'/2) rises from ~-0.00 to only +0.5 on super-horizon k: finite, since numerator and D_eff both scale as k^2; phi+psi moves by <1e-4 at z>=264.
See stab_analytic.out for c2_crit(k), stab_modes.out for eigenvalues, growth and near-critical response.
Slow response: free-streaming relics replace W0 by W_inf = -(1/3) a^-4 (g_s/(2pi)^3) Int 4 pi q^2 dq (df0/dln q) q w/v > W0 (k>>H).
 - scalar modes: harmless because c2 k^2 dominates there.
 - transverse modes (exist only if u is a general Einstein-aether vector, NOT in khronometric theory): no c2 k^2, only c1 k^2. For c1->0 the bound for B becomes W_inf-based, c2 > 3.45e-3 (set at z~0); integrated growth with c1=c14=2e-7 reaches e^35 at c2=2.5e-3, e^3.6 at 3.0e-3, below e^1 at 3.2e-3. WKB estimate without vector metric perturbations [N, partial]. c1~c2 (fast spin-1) removes it.

## 9. Lensing / ISW
Metric only: phi = eta - H alpha, psi = alpha' + H alpha, phi - psi = (3/2)(a^2/M^2)(rho+P) sigma/k^2. Photons couple to the metric, so lensing potential, ISW (phi'+psi') and the line-of-sight sources keep the CLASS form (eta, alpha, alpha', h').
phi+psi = 2 eta - 2H alpha - (3/2)(a^2/M^2)(rho+P)sigma/k^2.
Tensors: c13 = 0, so speed 1 and unmodified M; relic anisotropic stress as standard with q/eps -> v and weight q v; w does not enter at linear order [A].
