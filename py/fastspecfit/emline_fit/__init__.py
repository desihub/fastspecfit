from .interface import (
    EMLine_Objective,
    build_model          as EMLine_build_model,
    MultiLines           as EMLine_MultiLines,
    find_peak_amplitudes_and_fluxes as EMLine_find_peak_amplitudes_and_fluxes,
)

from .solver import VarProSolver as EMLine_Solver

from .params_mapping import ParamsMapping as EMLine_ParamsMapping
