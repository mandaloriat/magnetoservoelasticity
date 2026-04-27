from pathlib import Path
import sys

from dolfin import *

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
  sys.path.insert(0, str(REPO_ROOT))

from magnetoservoelasticity.core import (
  assemble_system,
  build_piecewise_scalar_field,
  build_piecewise_vector_field,
  build_standard_spaces,
  load_mesh_context,
  print_mesh_info,
  solve_linear_system,
  write_pvd,
)

dolfin.set_log_active(True)
dolfin.set_log_level(1)

ctx = load_mesh_context()
mesh = ctx.mesh
subdomains = ctx.subdomains
boundaries = ctx.boundaries
dx = ctx.dx
dsi = ctx.dS

Int = SubMesh(mesh, subdomains, 2)
Ext = SubMesh(mesh, subdomains, 1)
print_mesh_info(mesh)

spaces = build_standard_spaces(mesh)
V0 = spaces["V0"]
V1 = spaces["V1"]
VN = spaces["VN"]
VL = spaces["VL"]
VV = spaces["VV"]
VM = VN * VL

# costruisco il campo di mu
mu0 = 4 * pi * 1e-7  # permeabilita' nel vuoto
mu = build_piecewise_scalar_field(V0, subdomains, [mu0, mu0, mu0])

# costruisco il campo di magnetizzazione permanente (in questo esercizio e' nullo)
mr = build_piecewise_vector_field(
  V1,
  subdomains,
  [0, 0, 0],
  [0, 0, 0],
  [0, 0, 0],
)


#sistema
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)
j=1e6
J=Constant([0,0,j])
Js=J*0.35/2

lhs = (inner(rot(ua), rot(va))/mu    +\
  inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
rhs = inner(jump(va),Js)*(dsi(3)+dsi(4))
a, b = assemble_system(lhs, rhs)
solve_linear_system(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B,VV)
write_pvd(BL, "Bs.pvd")

