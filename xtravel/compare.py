# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Old path of ``xtravel.reference.compare`` (M7, D44): an alias of the same module, kept for a
while for external scripts."""
import sys

from .reference import compare as _module

sys.modules[__name__] = _module
