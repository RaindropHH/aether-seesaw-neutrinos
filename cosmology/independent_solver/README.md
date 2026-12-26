# independent_solver: Newtonian-gauge check of the modified CLASS
Written from derive_action/EQUATIONS.md (second derivation) without reading the modified CLASS or class_tests.
**In this repository** only the `out/cl_*.npz` spectra are kept. `out/class_ref.npz`, `out/model_*.npz`, `out/nearcrit_B.npz` and `out/eftcamb/` were left out because of their size; the scripts below make them again.

**Code.** `nboltz.c` (build: `./build.sh`) + driver `nb.py`. State: phi, CDM, baryons, photons T+P (l<=20..40), relics X_l(q) (24 Gauss-Laguerre nodes x channels, l<=26..45), and for c14>0 theta_u and A_u. phi from the 0i equation; the 00 equation is only monitored (`res00`). c14=0: theta_u from the 2x2 algebraic solve. No tight coupling, streaming or fluid approximation; ESDIRK4(3)6L[2]SA, exact O(N) stage solves. Relic Newtonian equations: X0'=-kvX1+4phi'-(4/3)w thu; X1'=(kv/3)(X0-2X2)+(4k/3)(eps/q)psi; X2'=(kv/5)(2X1-3X3)+(8/15)w thu, X=-4Psi/(dlnf0/dlnq).

**Parameters.** omega_b=.02237, omega_cdm=.12, h=.6736 (true expansion rate), T=2.7255, N_eff=3.044, YHe=.2454 (fixed), tau=.0544 (z_reio solved per model), A_s=2.1e-9 at .05/Mpc, n_s=.9649, flat.
**Closure.** omega_i=Omega_i h^2 with G=G_N; omega_Lambda = (1+3c2/2)h^2 - omega_gamma - omega_b - omega_c - omega_relic(a=1); omega_relic(today) is negative for B.
**Thermal history.** x_e(z), T_b, c_b^2 from unmodified class_ref LCDM (HyRec); x_e is multiplied by the ratio of my own effective 3-level-atom solutions with the model H(z) and the LCDM H(z) (`rec='peebles'`; response checked against HyRec for N_ur=3.044->3.3: right to 2-3% of the shift). `*_fixedxe` files use x_e(z) unchanged. `*_fixedtheta`: h changed to keep theta_* of GR.

**Run.** `python ref_class.py` (once), `run_all.py [transfers] [cl]` (~25 min, 10 cores), `nearcrit.py`, `analyse.py`; tests t1..t7, `compare_derivations.py`, `quad.py`. NB_TMP = folder for the Bessel cache (jl.npy, 130 MB).

**Outputs in out/**
- `model_<name>.npz`: k [1/Mpc], z, `tr_*`[k,z] normalised to primordial curvature +1 (CLASS sign): phi, psi, phid (phi'), thu (Newtonian theta_u), thu_c (theta_u relative to CDM = synchronous theta_u), dc,tc,db,tb,F0=delta_g,F1,F2 (Newtonian), drn,qn (relic delta rho and momentum density in omega units), Dcb_cdm, db_cdm (synchronous/CDM-frame contrasts), Dtot_poisson (total comoving contrast from phi; use it at k tau<<1), Deff (D_eff relative to c2(k^2/g+3(H^2-H'))), res00; kP,zP,P_cb,P_m (including relics),P_weyl [Mpc^3]; bg_*; omega_L, thstar (100 theta*), rstar, margin.
- `cl_<name>.npz`: l, tt, ee, te (unlensed, dimensionless C_l), pp (line of sight, valid l<~100), pp_limber (use for l>=60).
- names: GR, c2only_* (massless), B_*, A_*, Bcrit_x(1+eps), nearcrit_B, class_ref, eftcamb/*.

**Known limits.** Newtonian density contrasts at k tau<<1 cancel: relative error of Dcb_cdm is 1-2% at k=1e-4 for z=264 (absolute error ~1e-5). Photon/relic hierarchies reflect at late times (harmless for the listed outputs). Lensed C_l not computed. pp above l~1000 is 0.5% low in absolute value, ratios are better.
**EFTCAMB.** setup/eftcamb_out c2>0 files use EFTCAMB_turn_on_time=1e-2 (GR perturbations before z=99) and are not valid references; use out/eftcamb/*_ton_1e-08_*.
