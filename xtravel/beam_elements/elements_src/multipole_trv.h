// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// SextupoleTrv, OctupoleTrv: TRAVEL cards 18 and 26, bit-exact ports of SUBROUTINE SEXT
// (Sextupole.f90) and OCTUP (Octupole.f90), d452ecc, as SEXTUPOLE / OCTUPOLE call them: two
// half steps per section, D2 = FLL / NS, with SPACECHARGES, DECAY and RFPHASE between the halves
// (handled outside, as for the drift).
//
// TRAVEL frame (D12): x, px = x', y, py = y', zeta = phase [rad], delta = CORD(6),
// charge_ratio = CORD(8), chi = CORD(9) [GeV], p0c = P0, mass0 = MASS, q0 = CHARGE.
// Fortran X**2 is x * x; gfortran -O3 expands DLEN**3 = (d*d)*d, DLEN**4 = (d*d)*(d*d),
// DLEN**5 = ((d*d)*d)*(d*d) (checked on 1e5 values with the reference build flags).
// Every expression keeps Fortran's left-to-right order (no FMA in the reference build).

#ifndef XTRAVEL_MULTIPOLE_TRV_H
#define XTRAVEL_MULTIPOLE_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"


// VZ = BETAP(NR) * CLIGHT / SQRT(1.D0+TAN(CORD(2,NR))**2+TAN(CORD(4,NR))**2)
GPUFUN
double TrvMultipole_vz(double const betap, double const xp, double const yp){
    double const tx = tan(xp);
    double const ty = tan(yp);
    return betap * TRV_CLIGHT / sqrt(1.0 + tx * tx + ty * ty);
}


#endif /* XTRAVEL_MULTIPOLE_TRV_H */
