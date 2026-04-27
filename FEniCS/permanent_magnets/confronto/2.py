from dolfin import *
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
#plot(boundaries)
cyl_mesh = SubMesh(mesh, subdomains, 1)
cube_mesh = SubMesh(mesh, subdomains, 2)
#plot(cyl_mesh,title="Il magnete cilindrico")
#plot(cube_mesh,title="lo spazio intorno")
#interactive()
#exit()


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

br=Constant([0.,0.,1.])#il campo magnetico permanente nel magnete
mr=br/mu0

Jn = Constant([0.,0.,1.])

v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) = split(u)
A = Function(VM)

lhs = (inner(rot(ua), rot(va))/mu0 +\
      inner(grad(vp), ua) + inner(va, grad(up)) ) * dx(1) +\
      (inner(rot(ua), rot(va))/mu0 +\
      inner(grad(vp), ua) + inner(va, grad(up)) )* dx(2)
rhs = inner(va('-'),cross(mr('-'),n('-'))) * (dsi(1)+dsi(2)) 
a = assemble(lhs)
b = assemble(rhs)


solve(a, A.vector(), b)

VV = VectorFunctionSpace(mesh, "Lagrange", 1)
#HL = Function(VV)
(As, p) = split(A)
B = rot(As)
AL = project(As, VV)
BL = project(B, VV)
fid = File("B2.pvd")
fid << BL
#fid << AL
#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
plot(BL)
interactive()