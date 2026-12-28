// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// QuadrupoleTrv: TRAVEL card 5 (quadrupole), bit-exact port of SUBROUTINE QUADRUPOLE and QUADR
// (Quadrupole.f90) and FOCUS (Focus.f90), commit d452ecc, as RayRun calls them for card 5
// without fringe fields: D2 = FLL / NS, CALL QUADRUPOLE(D2, BSTRENGTH, PAPER) NS times.
//
// TRAVEL frame (D12): x, px = x', y, py = y', zeta = phase, delta = CORD(6),
// charge_ratio = charge state CORD(8), chi = mass CORD(9), p0c = P0 [GeV/c], mass0 = MASS.
//
// MULTIABERRATIONS (QuadFringe.f90; acts once card 25 sets DB) before the first and after the
// second QUADR of each section. Not here: the Colton model QUADC (dead code, Q3), the fringe
// fields (QuadFringeTrv, quad_fringe_trv.h), SC / decay / RFPHASE between the half sections
// (separate elements, Quadrupole.f90:57-65).

#ifndef XTRAVEL_QUADRUPOLE_TRV_H
#define XTRAVEL_QUADRUPOLE_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"

// TRAVEL's MULTIABERRATIONS loop DO NM = 1, MMAX: COSM(NM) = COS(ANG(NM)), SINM(NM) = SIN(ANG(NM)) is
// vectorised by gfortran -O3 into glibc libmvec calls, two lanes at a time (NM = 1-2, 3-4, ...),
// and the odd last NM (or MMAX = 1) is scalar SINCOS (objdump of the reference build). The vector
// cos/sin round differently from the scalar ones (Q40). libmvec is loaded RTLD_GLOBAL by
// quadrupole_trv.py; without it (non-x86_64) scalar cos/sin are used (not bit-exact for MMAX >= 2).
#if defined(__x86_64__) && defined(XO_CONTEXT_CPU) && !defined(XTRAVEL_NO_LIBMVEC)
#include <emmintrin.h>
__m128d _ZGVbN2v_cos(__m128d);
__m128d _ZGVbN2v_sin(__m128d);
#define XTRAVEL_HAVE_LIBMVEC 1
#endif

GPUFUN
void QuadrupoleTrv_cos_sin(QuadrupoleTrvData el, int64_t const mmax, double* cosm, double* sinm){
    int64_t nm = 0;
#ifdef XTRAVEL_HAVE_LIBMVEC
    if (mmax > 1){
        for (; nm + 1 < mmax; nm += 2){
            double a[2] = {QuadrupoleTrvData_get_ang(el, nm), QuadrupoleTrvData_get_ang(el, nm + 1)};
            __m128d const va = _mm_loadu_pd(a);
            _mm_storeu_pd(sinm + nm, _ZGVbN2v_sin(va));
            _mm_storeu_pd(cosm + nm, _ZGVbN2v_cos(va));
        }
    }
#endif
    for (; nm < mmax; nm++){
        double const a = QuadrupoleTrvData_get_ang(el, nm);
        cosm[nm] = cos(a);
        sinm[nm] = sin(a);
    }
}


// SUBROUTINE FOCUS (K2, DLEN, K, KL, R) (Focus.f90): 2x2 matrix (r1 r2; r3 r4).
GPUFUN
void QuadrupoleTrv_focus(double const k2, double const dlen, double* r1, double* r2,
                         double* r3, double* r4){
    double const k = sqrt(fabs(k2));            // K = SQRT(ABS(K2))
    double const kl = k * dlen;                 // KL = K * DLEN
    if (k2 == 0){                               // drift matrix, RETURN
        *r1 = 1.0; *r2 = dlen; *r3 = 0.0; *r4 = 1.0;
        return;
    }
    else if (k2 > 0){
        *r1 = cos(kl);                          // R(1) =  COS(KL)
        *r3 = -(sin(kl) * k);                   // R(3) = - SIN(KL) * K
    }
    else if (k2 < 0){
        *r1 = cosh(kl);                         // R(1) =  COSH(KL)
        *r3 = sinh(kl) * k;                     // R(3) =  SINH(KL) * K
    }
    else {
        // K2 is NaN: none of the Fortran branches assigns R(1), R(3) (left undefined there)
        *r1 = NAN; *r3 = NAN;
    }
    if (fabs(k2) < 0.001){                      // Taylor development to third order
        *r2 = dlen * (1.0 - k2 * (dlen * dlen) / 6.0);   // DLEN * (1.D0 - K2 * DLEN**2 / 6.D0)
    } else {
        *r2 = -(*r3 / k2);                      // R(2) = - R(3) / K2
    }
    *r4 = *r1;                                  // R(4) = R(1)
}


// SUBROUTINE MULTIABERRATIONS(DLEN, H1) for one particle; dlen is QUADRUPOLE's HALFDLEN.
// mmax: the highest NM with DB(NM) /= 0 (0: RETURN).
GPUFUN
void QuadrupoleTrv_multiaberrations(QuadrupoleTrvData el, LocalParticle* part, int64_t const mmax,
                                    double const* cosm, double const* sinm,
                                    double const dlen, double const c1){
    double const x = LocalParticle_get_x(part);
    double const y = LocalParticle_get_y(part);
    double dbx = 0.0, dby = 0.0, dbs = 1.0, dbt = 0.0, dbc = 0.0;
    for (int64_t nm = 0; nm < mmax; nm++){
        double const db = QuadrupoleTrvData_get_db(el, nm);
        if (db != 0){
            dbx = dbx + db * (dbc * cosm[nm] - dbs * sinm[nm]);
            dby = dby + db * (dbc * sinm[nm] + dbs * cosm[nm]);
        }
        dbt = dbc * x + dbs * y;                 // DBT = DBC * CORD(1,NR) + DBS * CORD(3,NR)
        dbs = dbs * x - dbc * y;                 // DBS = DBS * CORD(1,NR) - DBC * CORD(3,NR)
        dbc = dbt;
    }
    double const p1 = LocalParticle_get_p0c(part) * (1.0 + LocalParticle_get_delta(part));
    double const caysq = c1 * LocalParticle_get_charge_ratio(part) / p1;
    // CORD(2,NR) = CORD(2,NR) - CAYSQ * DLEN * DBY;  CORD(4,NR) = CORD(4,NR) + CAYSQ * DLEN * DBX
    LocalParticle_set_px(part, LocalParticle_get_px(part) - caysq * dlen * dby);
    LocalParticle_set_py(part, LocalParticle_get_py(part) + caysq * dlen * dbx);
}


// One QUADR call (Quadrupole.f90:91-184) for one particle; dlen is QUADRUPOLE's HALFDLEN.
GPUFUN
void QuadrupoleTrv_quadr(LocalParticle* part, double const dlen, double const c1,
                         double const dt0, double const twopifreq, double const betap){
    // P1 = P0 * (1.D0 + CORD(6,NR));  CAYSQ = C1 * CORD(8,NR) / P1
    double const p1 = LocalParticle_get_p0c(part) * (1.0 + LocalParticle_get_delta(part));
    double const caysq = c1 * LocalParticle_get_charge_ratio(part) / p1;

    double const x = LocalParticle_get_x(part);
    double const xp = LocalParticle_get_px(part);
    double const y = LocalParticle_get_y(part);
    double const yp = LocalParticle_get_py(part);

    // VZ1 = BETAP(NR) * CLIGHT / SQRT(ABS(1.D0+TAN(CORD(2,NR))**2+TAN(CORD(4,NR))**2))
    double const t1x = tan(xp);
    double const t1y = tan(yp);
    double const vz1 = betap * TRV_CLIGHT / sqrt(fabs(1.0 + t1x * t1x + t1y * t1y));

    double rh1, rh2, rh3, rh4, rv1, rv2, rv3, rv4;
    QuadrupoleTrv_focus(caysq, dlen, &rh1, &rh2, &rh3, &rh4);     // FOCUS(+CAYSQ, ...)
    double const xn = rh1 * x + rh2 * xp;                           // RH(1)*X + RH(2)*XP
    double const xpn = rh3 * x + rh4 * xp;                          // RH(3)*X + RH(4)*XP
    QuadrupoleTrv_focus(-caysq, dlen, &rv1, &rv2, &rv3, &rv4);    // FOCUS(-CAYSQ, ...)
    double const yn = rv1 * y + rv2 * yp;
    double const ypn = rv3 * y + rv4 * yp;
    LocalParticle_set_x(part, xn);
    LocalParticle_set_px(part, xpn);
    LocalParticle_set_y(part, yn);
    LocalParticle_set_py(part, ypn);

    // VZ2 = BETAP(NR) * CLIGHT / SQRT(1.D0+TAN(CORD(2,NR))**2+TAN(CORD(4,NR))**2)
    double const t2x = tan(xpn);
    double const t2y = tan(ypn);
    double const vz2 = betap * TRV_CLIGHT / sqrt(1.0 + t2x * t2x + t2y * t2y);

    double const vz = 0.5 * (vz1 + vz2);         // VZ = 0.5 * (VZ1 + VZ2)
    double const dt = dlen / vz;                 // DT = DLEN / VZ
    // CORD(5,NR) = CORD(5,NR) + TWOPIFREQ * ( DT - DT0 )
    LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) + twopifreq * (dt - dt0));
}


GPUFUN
void QuadrupoleTrv_track_local_particle(QuadrupoleTrvData el, LocalParticle* part0){
    double const length = QuadrupoleTrvData_get_length(el);
    double const bstrength = QuadrupoleTrvData_get_bstrength(el);
    double const raper = QuadrupoleTrvData_get_raper(el);
    int64_t const ns = QuadrupoleTrvData_get_ns(el);
    int64_t const n_half_steps = QuadrupoleTrvData_get_n_half_steps(el);
    double const twopifreq = QuadrupoleTrvData_get_twopifreq(el);
    int64_t const half_offset = QuadrupoleTrvData_get_half_offset(el);
    int64_t mmax = 0;                             // MMAX: last II with DB(II) /= 0
    for (int64_t ii = 0; ii < 20; ii++){
        if (QuadrupoleTrvData_get_db(el, ii) != 0) mmax = ii + 1;
    }
    double cosm[20], sinm[20];
    QuadrupoleTrv_cos_sin(el, mmax, cosm, sinm);

    double const d2 = length / (double) ns;       // RayRun card 5: D2 = FLL / NS
    double const halfdlen = 0.5 * d2;             // QUADRUPOLE: HALFDLEN = 0.5D0 * DLEN
    double const h1 = bstrength / raper;          // QUADRUPOLE: H1 = BSTRENGTH / RAPER
    double const c1 = h1 * TRV_CLIGHT * 1.e-9;    // QUADR: C1 = H1 * CLIGHT * 1.E-9

    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){   // TRAVEL skips CORD(7) /= 0
            // QUADR: BETA0 = P0 / SQRT(P0**2 + MASS**2); V0 = BETA0 * CLIGHT; DT0 = DLEN / V0
            double const p0 = LocalParticle_get_p0c(part);
            double const mass = LocalParticle_get_mass0(part);
            double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);
            double const v0 = beta0 * TRV_CLIGHT;
            double const dt0 = halfdlen / v0;
            // BETAP(NR) (Beam_mod.f90:184-185); CORD(6) and CORD(9) do not change in QUADR
            double const p1 = p0 * (1.0 + LocalParticle_get_delta(part));
            double const massp = LocalParticle_get_chi(part);
            double const betap = p1 / sqrt(p1 * p1 + massp * massp);
            // Each section: MULTIABERRATIONS, QUADR(HALFDLEN) | QUADR(HALFDLEN), MULTIABERRATIONS
            // (no SC/decay/RFPHASE here); half_offset = 1: this element starts at a second half
            for (int64_t i = 0; i < n_half_steps; i++){
                int64_t const first = ((i + half_offset) % 2) == 0;
                if (first && mmax > 0) QuadrupoleTrv_multiaberrations(el, part, mmax, cosm, sinm, halfdlen, c1);
                QuadrupoleTrv_quadr(part, halfdlen, c1, dt0, twopifreq, betap);
                if (!first && mmax > 0) QuadrupoleTrv_multiaberrations(el, part, mmax, cosm, sinm, halfdlen, c1);
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_QUADRUPOLE_TRV_H */
