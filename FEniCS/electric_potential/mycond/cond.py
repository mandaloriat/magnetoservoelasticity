from dolfin import *

c = Cone(Point(0, 0, -1), Point(0, 0, 1), 10, 10)
mesh = Mesh(c, 40)

plot(mesh)

# Structure sub domain
class Boundary(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary
class Sopra(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary and x[2]>0.99
class Sotto(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary and x[2]<-0.99
def ref_phi(x, on_boundary):
  return on_boundary and x[2]<-0.99


markers = FacetFunctionSizet(mesh, 0)
Boundary().mark(markers, 1)
Sopra().mark(markers, 2)
Sotto().mark(markers, 3)
ds = ds[markers]
plot(markers)
VL = FunctionSpace(mesh, "Lagrange", 1)
n = FacetNormal(mesh)
eps=1#8.854*0.000000000001
rho1=1000
rho2=-1000

v = TestFunction(VL)
u = TrialFunction(VL)
phi=Function(VL)

phi0 = Constant(0.)
bc = DirichletBC(VL, phi0, ref_phi)
lhs = inner(nabla_grad(u), nabla_grad(v)) * dx
rhs = rho1 * v * ds(2) +rho2 * v *ds(3)
problem= LinearVariationalProblem(lhs, rhs, phi)
solver= LinearVariationalSolver(problem)
solver.solve()

E = grad(phi)
plot(E,title="Campo elettrico E = grad(phi)")

interactive()
