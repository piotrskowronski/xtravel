# Cards 1, 10, 60-69: random addition, absorber, absorber in a field map (d452ecc)

## Card 1: RANDADD (RandAdd.f90)
Card: `1 dx[cm] dx'[mrad] dy[cm] dy'[mrad] dphi[deg] dp[%] [pshift GeV/c]`. Per alive particle,
in INDX order, 6 RANDOM_NUMBER u1..u6:
x += SPREAD(1) sqrt(1 - u1) cos(2 pi u2), x' += SPREAD(2) sqrt(1 - u1) sin(2 pi u2) (uniform in
the ellipse), likewise y, y' with u3, u4; phase += SPREAD(5) (2 u5 - 1);
P1 = P0 (1 + dp) + SPREAD(6) P0 (2 u6 - 1) + PSHIFT, dp = (P1 - P0) / P0; P1 <= 0: stopped.
ISPHYSICAL but no ADDPHYSICAL (a particle stopped here gets the NELM of the previous element).

## Card 10: ABSORBER (Absorber.f90)
Card: `10 L[m] Z A rho[g/cm3] I[GeV] eps/eps0 [X0[g/cm2] Moliere B[kG]]`. NS sections, each two
half steps of D2 / 2 with SPACECHARGES, DECAY, RFPHASE between. A half step:
1. ENERGYLOSS: CST3 = 0.3 MASSEL Z / A, CST2 = 2 MASSEL / I; density effect
   DELTA = CST3 / beta^2 log(eps) if beta <= eps, else CST3 / beta^2 log((eps - 1) / (1 - beta^2)
   + (1 + eps beta^2) / (eps - 1)) (NaN for eps < 1, Q53); dE/dx = CST3 / beta^2 (log((CST2 gamma^2
   beta^2)^2) - 2 beta^2 - DELTA) per g/cm2; the reference over DLEN, a particle over
   DS = DLEN sqrt(1 + sin^2 x' + sin^2 y'); new momentum from the energy; the phase moves by
   TWOPIFREQ (DT - DT0) with log-mean transit times. W <= 0: stopped.
2. SOLO(D2 / 2, B) with TWOPIFREQ = 0, then TWOPIFREQ = TWOPI FREQ.
3. MULTISCAT if Moliere /= 0: theta0 = 13.6 sqrt(t) (1 + 0.038 log t) Moliere / (beta P[MeV/c]),
   t = DZ[cm] / (X0 / rho); with 4 GAUSSDEV z1..z4:
   dx = DZ theta0 (z1 / sqrt(12) + z2 / 2), dx' = z2 theta0, likewise y.
Port: `EnergyLossTrv`, `MultiScatTrv` (C), `SolenoidTrv`, `TwopifreqResetTrv` (D39, D42).

## Cards 60-69: EBABS2D (EB2DAbs.f90)
Card: `6t L[m] Z A rho I eps 'file' [phase[deg] Escale Bscale]`, t the field type as for 40-49.
EBINIT2D(file, t, L, DPHI) (PHI0 not added, Q52). NS x [EBABS2D(D2 / 2), SPACECHARGES(D2),
DECAY(D2), EBABS2D(D2 / 2)]. EBABS2D: the EBMAP2D integration with the field of one z line
(linear in r) and the drag F(7) = rho dE/dx GEV in the equations of motion:
x'' = (Lorentz) - F(7) 100 / (EV beta^3 gamma^2) x' (E and B, or B), and
x'' = q/m E + F(7) / beta x' (E only; the sign and units differ, Q52). Port: `trv_ebabs2d`.

## Native xsuite equivalent
Card 1: NumPy on `xt.Particles` (as xtravel does). Card 10: xcoll (`EverestBlock`: Bethe-Bloch
and multiple scattering with its own models) for a foil; the solenoid part `xt.UniformSolenoid`.
Cards 60-69: none (field map with matter); not planned.
