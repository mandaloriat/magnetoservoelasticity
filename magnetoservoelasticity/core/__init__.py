"""Core utilities for magnetoservoelasticity simulations."""

from .materials import build_piecewise_scalar_field, build_piecewise_vector_field
from .mesh import MeshContext, load_mesh_context, print_mesh_info
from .output import write_pvd
from .solver import SolverConfig, assemble_system, solve_linear_system
from .spaces import build_electric_spaces, build_standard_spaces

__all__ = [
	"MeshContext",
	"SolverConfig",
	"assemble_system",
	"build_electric_spaces",
	"build_piecewise_scalar_field",
	"build_piecewise_vector_field",
	"build_standard_spaces",
	"load_mesh_context",
	"print_mesh_info",
	"solve_linear_system",
	"write_pvd",
]
