from dataclasses import dataclass
from typing import Optional

from dolfin import KrylovSolver, assemble


@dataclass
class SolverConfig:
    method: str = "bicgstab"
    preconditioner: str = "hypre_amg"
    relative_tolerance: float = 1e-10
    absolute_tolerance: float = 1e-12
    maximum_iterations: int = 10000


def assemble_system(lhs_form, rhs_form):
    return assemble(lhs_form), assemble(rhs_form)


def solve_linear_system(matrix, solution_vector, rhs_vector, config: Optional[SolverConfig] = None):
    if config is None:
        config = SolverConfig()

    solver = KrylovSolver(config.method, config.preconditioner)
    solver.parameters["relative_tolerance"] = config.relative_tolerance
    solver.parameters["absolute_tolerance"] = config.absolute_tolerance
    solver.parameters["maximum_iterations"] = config.maximum_iterations
    solver.solve(matrix, solution_vector, rhs_vector)
