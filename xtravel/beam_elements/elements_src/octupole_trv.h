// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// OctupoleTrv (card 26): see multipole_trv.h.

#ifndef XTRAVEL_OCTUPOLE_TRV_H
#define XTRAVEL_OCTUPOLE_TRV_H

#include "xtravel/beam_elements/elements_src/multipole_trv.h"


// SUBROUTINE OCTUP(DLEN, H3) for one particle
GPUFUN
void OctupoleTrv_half_step(LocalParticle* part, double const dlen, double const h3,
                           double const twopifreq){
    double const p0 = LocalParticle_get_p0c(part);
    double const mass = LocalParticle_get_mass0(part);
    double const charge = LocalParticle_get_q0(part);
    double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);
    double const wsync = sqrt(mass * mass + p0 * p0) - mass;    // SQRT(MASS**2 + P0**2) - MASS
    double const v0 = beta0 * TRV_CLIGHT;
    double const dt0 = dlen / v0;
    double const caysq0 = h3 * (charge * TRV_Q0) / (p0 * TRV_GEVC);
    double const c3 = h3 * TRV_CLIGHT * 1.E-9;
    double const dlen2 = dlen * dlen;
    double const dlen3 = dlen2 * dlen;
    double const dlen4 = dlen2 * dlen2;
    double const dlen5 = (dlen2 * dlen) * dlen2;

    double const x = LocalParticle_get_x(part);
    double const xp = LocalParticle_get_px(part);
    double const y = LocalParticle_get_y(part);
    double const yp = LocalParticle_get_py(part);
    double const x2 = x * x;
    double const xp2 = xp * xp;
    double const y2 = y * y;
    double const yp2 = yp * yp;
    double const p1 = p0 * (1.0 + LocalParticle_get_delta(part));
    double const caysq = c3 * LocalParticle_get_charge_ratio(part) / p1;
    double const massp = LocalParticle_get_chi(part);
    double const energy = sqrt(massp * massp + p1 * p1) - massp;          // ENERGY(NR)
    double const dw = energy - wsync;
    double const say = caysq0 - caysq * dw;
    double const dd1 = 3.0 * y2 - x2;
    double const dd2 = dd1 - (2.0 * y2);
    double const dd3 = yp2 - xp2;
    double const dd4 = dd3 + (2.0 * yp2);
    double const dd5 = dd2 - (2.0 * x2);
    double const dd6 = 2.0 * y * yp;
    double const dd7 = 2.0 * x * xp;
    double const dd8 = dd3 - (2.0 * xp2);
    double const betap = p1 / sqrt(p1 * p1 + massp * massp);
    double const vz1 = TrvMultipole_vz(betap, xp, yp);

    double const nx = x + dlen * xp
        + say * (  0.50 * dlen2 * x * dd1
                 + 0.50 * dlen3 * (x * dd6 + xp * dd2)
                 + 0.25 * dlen4 * (x * dd3 + xp * dd6)
                 + 0.05 * dlen5 * xp * dd4);
    double const ny = y + dlen * yp
        + say * (- (0.50 * dlen2 * y * dd5)
                 + 0.50 * dlen3 * (y * dd7 - yp * dd2)
                 + 0.25 * dlen4 * (-(y * dd3) + yp * dd7)
                 - 0.05 * dlen5 * yp * dd8);
    double const nxp = xp + say * (         dlen * x * dd1
                                   + 1.50 * dlen2 * (x * dd6 + xp * dd2)
                                   +        dlen3 * (xp * dd6 + x * dd3)
                                   + 0.25 * dlen4 * xp * dd4);
    double const nyp = yp + say * (- (dlen * y * dd5)
                                   + 1.50 * dlen2 * (y * dd7 - yp * dd2)
                                   +        dlen3 * (yp * dd7 - y * dd3)
                                   - 0.25 * dlen4 * yp * dd8);
    LocalParticle_set_x(part, nx);
    LocalParticle_set_y(part, ny);
    LocalParticle_set_px(part, nxp);
    LocalParticle_set_py(part, nyp);
    double const vz2 = TrvMultipole_vz(betap, nxp, nyp);
    double const vz = 0.5 * (vz1 + vz2);
    double const dt = dlen / vz;
    LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) + twopifreq * (dt - dt0));
}


GPUFUN
void OctupoleTrv_track_local_particle(OctupoleTrvData el, LocalParticle* part0){
    double const length = OctupoleTrvData_get_length(el);
    int64_t const ns = OctupoleTrvData_get_ns(el);
    int64_t const n_half_steps = OctupoleTrvData_get_n_half_steps(el);
    double const twopifreq = OctupoleTrvData_get_twopifreq(el);
    double const bstrength = OctupoleTrvData_get_bstrength(el);
    double const raper = OctupoleTrvData_get_raper(el);
    double const dlen = length / (double) ns;
    double const halfdlen = 0.5 * dlen;
    double const h3 = bstrength / ((raper * raper) * raper);   // BSTRENGTH / RAPER**3
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            for (int64_t i = 0; i < n_half_steps; i++){
                OctupoleTrv_half_step(part, halfdlen, h3, twopifreq);
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_OCTUPOLE_TRV_H */
