# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Old path of ``xtravel.reference.rf_gap_reference`` (M7, D44): an alias of the same module, kept for a
while for external scripts."""
import sys

from .reference import rf_gap_reference as _module

sys.modules[__name__] = _module
