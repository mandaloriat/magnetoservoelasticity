from dolfin import *
from IPython import embed
c = Cone(Point(0, 0, -10), Point(0, 0, 10), 1, 1)
mesh = Mesh(c, 40)

plot(mesh)

# Structure sub domain
class Boundary(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary
class Coil(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary and abs(x[2])<=5
class Sopra(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary and x[2]>9.9 
markers = FacetFunctionSizet(mesh, 0)
Boundary().mark(markers, 1)
Sopra().mark(markers, 2)
Coil().mark(markers, 3)
ds = ds[markers]

plot(markers)
VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)
#pippo = Expression("1.")
#pippof = project(pippo, VL)
#pippos = pippof *ds()
#pippos1 = pippof *ds1()
#a1 = assemble(pippos)
#a2 = assemble(pippos1)
VM = VN * VL
n = FacetNormal(mesh)
mu=4*pi*1e-7
Jn = Constant([0., 0., 1.])

v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) = split(u)
A = Function(VM)

lhs = (inner(rot(ua), rot(va))/mu +\
	inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
rhs = inner(va, cross(n, Jn)) * ds(3)
a = assemble(lhs)
b = assemble(rhs)


solve(a, A.vector(), b)

VL = VectorFunctionSpace(mesh, "Lagrange", 1)
#HL = Function(VL)
(As, p) = split(A)
B = rot(As)
AL = project(As, VL)
BL = project(B, VL)

embed()

Phi3 = inner(B('+'),n) * ds(2)
Phitot3 = assemble(Phi3)
print("Flusso sulla superficie 3 = ", Phitot3)
plot(As,title="Potenziale magnetico vettoriale A")
plot(B,title="Campo magnetico B=rot(A)")

file = File('B.pvd')
file << BL
#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
#plot(HL,title="Campo magnetico B=rot(A) proiettato")
interactive()
