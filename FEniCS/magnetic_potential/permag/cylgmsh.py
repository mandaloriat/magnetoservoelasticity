from dolfin import *
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
#plot(boundaries)
cyl_mesh = SubMesh(mesh, subdomains, 1)
cube_mesh = SubMesh(mesh, subdomains, 2)
plot(cyl_mesh,title="Il magnete cilindrico")
plot(cube_mesh,title="lo spazio intorno")
#interactive()
#stop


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
mu0=4*pi*1e-7# la permeabilita' nel vuoto
chi=10000# la suscettivita' del metallo
mu=(1+chi)*mu0# permeabilita' del metallo

bm=Constant([0.,0.,1.])#il campo magnetico permanente nel magnete


v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) = split(u)
A = Function(VM)

lhs = (inner(rot(ua), rot(va))/mu +\
      inner(grad(vp), ua) + inner(va, grad(up)) ) * dx(1) +\
      (inner(rot(ua), rot(va))/mu0 +\
      inner(grad(vp), ua) + inner(va, grad(up)) )* dx(2)
rhs = (inner(rot(va),bm)/mu) * dx(1)
a = assemble(lhs)
b = assemble(rhs)


solve(a, A.vector(), b)

VL = VectorFunctionSpace(mesh, "Lagrange", 1)
(As, p) = split(A)
B = rot(As)
AL = project(As, VL)
BL = project(B, VL)
fid = File("B.pvd")
fid << BL
#fid << AL
#plot(As,title="Potenziale magnetico vettoriale A")
plot(B,title="Campo magnetico B=rot(A)")
plot(rot(B))
#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
#plot(HL,title="Campo magnetico B=rot(A) proiettato")

interactive()
