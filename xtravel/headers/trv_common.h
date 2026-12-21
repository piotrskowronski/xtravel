// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// Common header of all *Trv kernels: TRAVEL constants and the floating-point guard.

#ifndef XTRAVEL_TRV_COMMON_H
#define XTRAVEL_TRV_COMMON_H

#include "xtravel/headers/travel_constants.h"

// Bit-exactness with TRAVEL (D10) needs every multiply and add rounded separately, as the
// gfortran reference build does (x86-64 baseline, no FMA). With FMA instructions available,
// GCC contracts a*b+c into one fused operation by default (-ffp-contract=fast), which changes
// the last bits. Refuse to build rather than give silently different numbers.
#if defined(__FMA__) && !defined(XTRAVEL_ALLOW_FMA)
#error "xtravel *Trv kernels: compiled with FMA enabled (e.g. -march=native); TRAVEL bit-exactness needs no FMA contraction. Remove the -march flag, or define XTRAVEL_ALLOW_FMA to accept last-bit differences."
#endif

#endif /* XTRAVEL_TRV_COMMON_H */
