# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""C sources of the *Trv elements. With XTRAVEL_CONSTANTS=codata (read once, when xtravel is
imported) every kernel is compiled with XTRAVEL_CODATA defined, which selects the CODATA block of
travel_constants.h (M4, decision D24). The default is TRAVEL's constants, bit-exact (D3)."""
from ..constants import CONSTANTS


def trv_sources(header: str) -> list:
    """``_extra_c_sources`` for an element whose kernel is elements_src/<header>."""
    defs = ["#define XTRAVEL_CODATA"] if CONSTANTS == "codata" else []
    return defs + [f'#include "xtravel/beam_elements/elements_src/{header}"']
