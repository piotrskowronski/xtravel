// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// SelectNDTrv: per-particle part of TRAVEL card 28 (SUBROUTINE SELTWISS, SelTwiss.f90, d452ecc).
// The Python block (SelectNDBlockTrv) computes the inverted sigma matrix SIGM (N x N, row-major
// here: sigm[(j-1)*n + (k-1)] = SIGM(J,K)), ETEST, the plane references ID and the averages XAV(5),
// XAV(6) exactly as SELTWISS; this kernel runs the WOOPA loop:
//     XT(1:4) = CORD(1:4); XT(5) = CORD(5) - XAV(5); XT(6) = ENERGY - XAV(6)
//     XC(2I-1) = XT(2 ID(I) - 1); XC(2I) = XT(2 ID(I))
//     EM = SUM_J (SUM_K SIGM(J,K) XC(K)) XC(J)          (in this order)
//     IF (EM > ETEST) count; IF (SIGN == -1) KILLPARTICLE
// n = 0 encodes SELTWISS's early RETURNs (nothing happens).

#ifndef XTRAVEL_SELECTND_TRV_H
#define XTRAVEL_SELECTND_TRV_H

#include "xtravel/headers/trv_common.h"
#include "xtravel/headers/trv_particles.h"

GPUFUN
void SelectNDTrv_track_local_particle(SelectNDTrvData el, LocalParticle* part0){
    int64_t const n = SelectNDTrvData_get_n(el);
    int64_t const sign = SelectNDTrvData_get_sign(el);
    double const etest = SelectNDTrvData_get_etest(el);
    double const xav5 = SelectNDTrvData_get_xav5(el);
    double const xav6 = SelectNDTrvData_get_xav6(el);
    int64_t const nelm = SelectNDTrvData_get_nelm(el);
    if (n < 2 || n > 6 || sign != -1){
        return;                                 // RETURN, or SIGN = 1: only counted
    }
    int64_t id[3];
    for (int i = 0; i < 3; i++){
        id[i] = SelectNDTrvData_get_id(el, i);
    }
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            double const m = LocalParticle_get_chi(part);                   // CORD(9) [GeV]
            double const p1 = LocalParticle_get_p0c(part) * (1.0 + LocalParticle_get_delta(part));
            double xt[6];
            xt[0] = LocalParticle_get_x(part);
            xt[1] = LocalParticle_get_px(part);
            xt[2] = LocalParticle_get_y(part);
            xt[3] = LocalParticle_get_py(part);
            xt[4] = LocalParticle_get_zeta(part) - xav5;
            xt[5] = (sqrt(m * m + p1 * p1) - m) - xav6;                     // ENERGY(NR) - XAV(6)
            double xc[6];
            for (int64_t i = 0; i < n / 2; i++){
                xc[2 * i] = xt[2 * id[i] - 2];
                xc[2 * i + 1] = xt[2 * id[i] - 1];
            }
            double em = 0.0;
            for (int64_t j = 0; j < n; j++){
                double xv = 0.0;
                for (int64_t k = 0; k < n; k++){
                    xv = xv + SelectNDTrvData_get_sigm(el, j * n + k) * xc[k];
                }
                em = em + xv * xc[j];
            }
            if (em > etest){
                TrvParticle_kill(part, nelm);   // 'OUTSIDE SELECTION ELLIPSE'
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_SELECTND_TRV_H */
