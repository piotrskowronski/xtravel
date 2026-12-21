# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
import xobjects as xo
import xtrack as xt


class ApertureTrv(xt.BeamElement):
    """One application of TRAVEL's aperture constraints (APPLYAPERTURE), bit-exact (D10).

    TRAVEL applies them before and after the body of every physical element while card 13 has
    them on; ``xtravel.lattice`` inserts ApertureTrv there. Parameters as card 15 stores them
    (QAP, TRAVEL internal units), 0 = shape off:

    circ_r2 : r^2 [m^2];  ellips_a2, ellips_b2 : a^2, b^2 [m^2] (both > 0 for the ellipse);
    hyper_k : c^2 / 2 [m^2] (lost if |x y| > hyper_k);  slit_w, slit_h : half widths [m];
    nelm : TRAVEL's physical-element number, stored as CORD(7) (``at_element``) of lost particles.
    """

    _xofields = {
        'circ_r2': xo.Float64,
        'ellips_a2': xo.Float64,
        'ellips_b2': xo.Float64,
        'hyper_k': xo.Float64,
        'slit_w': xo.Float64,
        'slit_h': xo.Float64,
        'nelm': xo.Int64,
    }

    isthick = False
    behaves_like_drift = False
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True      # see DriftTrv (D15)

    _extra_c_sources = [
        '#include "xtravel/beam_elements/elements_src/aperture_trv.h"',
    ]

    @classmethod
    def from_qap(cls, qap, nelm):
        """From TRAVEL's QAP(0:5) array."""
        return cls(circ_r2=qap[0], ellips_a2=qap[1], ellips_b2=qap[2], hyper_k=qap[3],
                   slit_w=qap[4], slit_h=qap[5], nelm=int(nelm))
