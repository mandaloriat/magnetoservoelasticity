from dataclasses import dataclass
from typing import Optional

from dolfin import Measure, Mesh, MeshFunction


@dataclass
class MeshContext:
    mesh: Mesh
    subdomains: Optional[MeshFunction]
    boundaries: Optional[MeshFunction]
    dx: Measure
    ds: Measure
    dS: Measure


def load_mesh_context(
    mesh_path: str = "mesh.xml",
    subdomains_path: Optional[str] = "mesh_physical_region.xml",
    boundaries_path: Optional[str] = "mesh_facet_region.xml",
) -> MeshContext:
    """Load mesh and region markers using legacy XML format used across this repository."""
    mesh = Mesh(mesh_path)

    subdomains = None
    boundaries = None

    if subdomains_path:
        subdomains = MeshFunction("size_t", mesh, subdomains_path)
    if boundaries_path:
        boundaries = MeshFunction("size_t", mesh, boundaries_path)

    dx = Measure("dx", domain=mesh, subdomain_data=subdomains)
    ds = Measure("ds", domain=mesh, subdomain_data=boundaries)
    dS = Measure("dS", domain=mesh, subdomain_data=boundaries)

    return MeshContext(
        mesh=mesh,
        subdomains=subdomains,
        boundaries=boundaries,
        dx=dx,
        ds=ds,
        dS=dS,
    )


def print_mesh_info(mesh: Mesh) -> None:
    print("Number of vertices:", mesh.num_vertices())
    print("Number of facets:", mesh.num_facets())
    print("Number of cells:", mesh.num_cells())
