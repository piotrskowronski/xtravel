// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// SextupoleTrv (card 18): see multipole_trv.h.

#ifndef XTRAVEL_SEXTUPOLE_TRV_H
#define XTRAVEL_SEXTUPOLE_TRV_H

#include "xtravel/beam_elements/elements_src/multipole_trv.h"


// SUBROUTINE SEXT(DLEN, H2) for one particle
GPUFUN
void SextupoleTrv_half_step(LocalParticle* part, double const dlen, double const h2,
                            int64_t const sec, double const twopifreq){
    double const p0 = LocalParticle_get_p0c(part);
    double const mass = LocalParticle_get_mass0(part);
    double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);     // P0 / SQRT(P0**2 + MASS**2)
    double const v0 = beta0 * TRV_CLIGHT;
    double const dt0 = dlen / v0;
    double const c2 = h2 * TRV_CLIGHT * 1.E-9;                  // H2 * CLIGHT * 1.E-9
    double const dlen2 = dlen * dlen;

    double const x = LocalParticle_get_x(part);
    double const xp = LocalParticle_get_px(part);
    double const y = LocalParticle_get_y(part);
    double const yp = LocalParticle_get_py(part);
    double const p1 = p0 * (1.0 + LocalParticle_get_delta(part));     // BETAP: P1
    double const massp = LocalParticle_get_chi(part);
    double const betap = p1 / sqrt(p1 * p1 + massp * massp);
    double const vz1 = TrvMultipole_vz(betap, xp, yp);
    double nx, nxp, ny, nyp;
    if (!sec){                                                  // first order: a drift
        nx = x + dlen * xp;
        nxp = xp;
        ny = y + dlen * yp;
        nyp = yp;
    }
    else {
        double const caysq = c2 * LocalParticle_get_charge_ratio(part) / p1;   // C2*CORD(8)/P1
        double u = x * x - y * y;
        double up = dlen * (x * xp - y * yp);
        double upp = dlen2 * (xp * xp - yp * yp);
        nx = x + dlen * (xp - caysq * (0.5 * u + up / 3.0 + upp / 12.0));
        nxp = xp - caysq * (u + up + upp / 3.0);
        u = x * y;
        up = dlen * (x * yp + xp * y);
        upp = dlen2 * xp * yp;
        ny = y + dlen * (yp + caysq * (u + up / 3.0 + upp / 6.0));
        nyp = yp + caysq * (u + u + up + upp / 1.5);
    }
    LocalParticle_set_x(part, nx);
    LocalParticle_set_px(part, nxp);
    LocalParticle_set_y(part, ny);
    LocalParticle_set_py(part, nyp);
    double const vz2 = TrvMultipole_vz(betap, nxp, nyp);
    double const vz = 0.5 * (vz1 + vz2);
    double const dt = dlen / vz;
    LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) + twopifreq * (dt - dt0));
}


GPUFUN
void SextupoleTrv_track_local_particle(SextupoleTrvData el, LocalParticle* part0){
    double const length = SextupoleTrvData_get_length(el);
    int64_t const ns = SextupoleTrvData_get_ns(el);
    int64_t const n_half_steps = SextupoleTrvData_get_n_half_steps(el);
    double const twopifreq = SextupoleTrvData_get_twopifreq(el);
    double const bstrength = SextupoleTrvData_get_bstrength(el);
    double const raper = SextupoleTrvData_get_raper(el);
    int64_t const sec = SextupoleTrvData_get_sec(el);
    double const dlen = length / (double) ns;                  // D2 = FLL / NS
    double const halfdlen = 0.5 * dlen;                        // HALFDLEN = 0.5D0 * DLEN
    double const h2 = bstrength / (raper * raper);             // BSTRENGTH / RAPER**2
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            for (int64_t i = 0; i < n_half_steps; i++){
                SextupoleTrv_half_step(part, halfdlen, h2, sec, twopifreq);
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_SEXTUPOLE_TRV_H */
