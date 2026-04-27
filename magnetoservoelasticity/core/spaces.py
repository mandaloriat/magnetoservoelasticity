from typing import Dict

from dolfin import FunctionSpace, VectorFunctionSpace


def build_standard_spaces(mesh) -> Dict[str, object]:
    """Create the function spaces most frequently reused in legacy scripts."""
    return {
        "V0": FunctionSpace(mesh, "DG", 0),
        "V1": VectorFunctionSpace(mesh, "DG", 0),
        "VN": FunctionSpace(mesh, "N1curl", 1),
        "VL": FunctionSpace(mesh, "Lagrange", 1),
        "VV": VectorFunctionSpace(mesh, "Lagrange", 1),
    }


def build_electric_spaces(mesh) -> Dict[str, object]:
    return {
        "VL": FunctionSpace(mesh, "Lagrange", 1),
        "VV": VectorFunctionSpace(mesh, "Lagrange", 1),
    }
