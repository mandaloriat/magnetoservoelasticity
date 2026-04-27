from pathlib import Path
import sys

from dolfin import *

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
	sys.path.insert(0, str(REPO_ROOT))

from magnetoservoelasticity.core import (
	build_electric_spaces,
	load_mesh_context,
	print_mesh_info,
	write_pvd,
)

ctx = load_mesh_context()
mesh = ctx.mesh
subdomains = ctx.subdomains
boundaries = ctx.boundaries
dx = ctx.dx
dsi = ctx.dS
#plot(boundaries)
Out = SubMesh(mesh, subdomains, 1)
Mid = SubMesh(mesh, subdomains, 2)
Int = SubMesh(mesh, subdomains, 3)
#plot(Int)
#plot(Mid)
#plot(Out)
#interactive()
print_mesh_info(mesh)
#interactive()
spaces = build_electric_spaces(mesh)
VL = spaces["VL"]
VV = spaces["VV"]
n = FacetNormal(mesh)
eps=8.8544*1e-12 
ri=1.#raggio cilindro interno
re=1.5#raggio cilindro esterno
h=0.2#spessore gap
sigma=1
v = TestFunction(VL)
u = TrialFunction(VL)
phi=Function(VL)
lhs = eps*inner(grad(u), grad(v)) * dx()
rhs = sigma * v('-') * (dsi(5)+dsi(6))- sigma * v('-')*(dsi(7)+dsi(8))
problem= LinearVariationalProblem(lhs, rhs, phi)
solver= LinearVariationalSolver(problem)
solver.solve()
E=grad(phi)
D=eps*E
integral=assemble(inner(E,D)*(dx(1)+dx(2)))
C=sigma*sigma*pi*pi*re*re*re*re/integral
Ct=eps*pi*re*re/h
EL=project(E,VV)
write_pvd(EL, "E.pvd")
print('C')
print('Computed		vs		Teoric')
print(C , '		vs		', Ct)
print('E : ', sigma/eps)