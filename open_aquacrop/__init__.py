"""open-aquacrop: a dependency-free, clean-room implementation of the FAO AquaCrop
(Irrigation and Drainage Paper No. 66) daily crop-water productivity model.

Validation status: ALPHA. Not affiliated with FAO and not yet benchmarked against
official FAO AquaCrop v7.x output files. See README.md and docs/FORMULATION.md.
"""

from .engine import *  # noqa: F401,F403
from .engine import __all__, __version__  # noqa: F401
