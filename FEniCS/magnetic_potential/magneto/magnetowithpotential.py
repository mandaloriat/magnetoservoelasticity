from dolfin import *
#from mshr import *

# box = Box(dolfin.Point(0, 0, 0), dolfin.Point(1, 1, 1))
# sphere = Sphere(dolfin.Point(0, 0, 0), 0.3)
# 
# domain = box - sphere
# #domain.set_subdomain(1, sphere)
# #domain.set_subdomain(2, box-sphere)
# 
# generator = CSGCGALMeshGenerator3D(domain)
# 
# mesh = dolfin.Mesh()
# generator.generate(mesh)

set_log_level(PROGRESS)

mesh = BoxMesh(0., 0., 0., 4., 4., 4., 16, 16, 16)

dolfin.plot(mesh, "3D mesh")

#mf = dolfin.MeshFunction("size_t", m, 2, m.domains())
#dolfin.plot(mf, "Subdomains")

#dfile = dolfin.File("domain.pvd")

#dfile << m

#dolfin.interactive()

#print(mesh)
VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)

VM = VN * VL

#print(V)

class LateralSurface1(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary and abs(x[0]) < DOLFIN_EPS and abs(x[2]-2.) < 0.5

class LateralSurface2(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary and abs(x[1]-4.) < DOLFIN_EPS and abs(x[2]-2.) < 0.5

class LateralSurface3(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary and abs(x[0]-4.) < DOLFIN_EPS and abs(x[2]-2.) < 0.5

class LateralSurface4(SubDomain):
    def inside(self, x, on_boundary):
        return on_boundary and abs(x[1]) < DOLFIN_EPS and abs(x[2]-2.) < 0.5

n = FacetNormal(mesh)

markers = FacetFunctionSizet(mesh, 0)
LateralSurface1().mark(markers, 1)
LateralSurface2().mark(markers, 2)
LateralSurface3().mark(markers, 3)
LateralSurface4().mark(markers, 4)
ds = ds[markers]

plot(markers)
mu=4*pi*0.0000001
mu_inv=1/mu
J1 = Constant([0., 1., 0.])
J2 = Constant([1., 0., 0.])
J3 = Constant([0., -1., 0.])
J4 = Constant([-1., 0., 0.])
Jn = Constant([0., 0., 1.])

v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) = split(u)
A = Function(VM)

lhs = (mu_inv*inner(rot(ua), rot(va)) +\
	inner(grad(vp), ua) + inner(va, grad(up)) ) * dx() #+\
#	mu_inv*inner(cross(rot(ua),n),va) *ds(1) + mu_inv*inner(cross(rot(ua),n),va) * ds(2) +\
#	mu_inv*inner(cross(rot(ua),n),va) *ds(3) + mu_inv*inner(cross(rot(ua),n),va) * ds(4)
rhs = inner(va, cross(n,Jn)) * ds(1) + inner(va, cross(n,Jn)) * ds(2) +inner(va, cross(n,Jn)) * ds(3) +inner(va, cross(n,Jn)) * ds(4)

a = assemble(lhs)
b = assemble(rhs)


solve(a, A.vector(), b)

VL = VectorFunctionSpace(mesh, "Lagrange", 1)
#HL = Function(VL)
(As, p) = split(A)
H = rot(As)
AL = project(As, VL)
HL = project(H, VL)
fid = File("domain.pvd")
fid << HL
plot(As,title="Potenziale magnetico vettoriale A")
plot(H,title="Campo magnetico B=rot(A)")
#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
#plot(HL,title="Campo magnetico B=rot(A) proiettato")
interactive()

