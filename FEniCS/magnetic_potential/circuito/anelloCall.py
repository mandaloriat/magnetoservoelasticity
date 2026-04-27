from dolfin import *
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
plot(boundaries)
Ring = SubMesh(mesh, subdomains, 1)
Air = SubMesh(mesh, subdomains, 2)
plot(Ring)

print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]
#interactive()

VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)
VM = VN * VL
n = FacetNormal(mesh)
mu0=4*pi*0.0000001# la permeabilita' nel vuoto
mu0_inv=1/mu0
chi=10000# la suscettivita' del ferro
mu=chi*mu0# permeabilita' del ferro
mu_inv=1/mu

Jn = Constant([0.,1.,0.])

v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) = split(u)
A = Function(VM)
lhs = (mu_inv*inner(rot(ua), rot(va)) +\
      inner(grad(vp), ua) + inner(va, grad(up)) ) * dx(1) +\
      (mu0_inv*inner(rot(ua), rot(va)) +\
      inner(grad(vp), ua) + inner(va, grad(up)) )* dx(2)
rhs = inner(va('-'), cross(n('-'),Jn)) * dsi(1) +\
      inner(va('-'), cross(n('-'),Jn)) * dsi(2) +\
      inner(va('-'), cross(n('-'),Jn)) * dsi(3) +\
      inner(va('-'), cross(n('-'),Jn)) * dsi(4)
a = assemble(lhs)
b = assemble(rhs)

solve(a, A.vector(), b)
VL = VectorFunctionSpace(mesh, "Lagrange", 1)
#HL = Function(VL)
(As, p) = split(A)
B = rot(As)
AL = project(As, VL)
BL = project(B, VL)
fid = File("B.pvd")
fid << BL
#fid << AL
plot(As,title="Potenziale magnetico vettoriale A")
plot(B,title="Campo magnetico B=rot(A)")
#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
#plot(HL,title="Campo magnetico B=rot(A) proiettato")

interactive()
