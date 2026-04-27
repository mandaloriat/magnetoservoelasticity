from dolfin import *
from IPython import embed
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
#plot(boundaries)
cyl_mesh = SubMesh(mesh, subdomains, 2)
cube_mesh = SubMesh(mesh, subdomains, 1)
plot(cyl_mesh)
plot(cube_mesh)
plot(boundaries)
#interactive()
#stop


print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dse = ds[boundaries]#per le superfici esterne
dsi = Measure('dS')[boundaries]#per le superfici interne
#interactive()

VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)
VM = VN * VL
n = FacetNormal(mesh)
mu=1#4*pi*0.0000001
mu_inv=1/mu


Jn = Constant([0.,0.,1.])

v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) = split(u)
A = Function(VM)

lhs = (mu_inv*inner(rot(ua), rot(va)) +\
	inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
rhs = inner(va('-'), cross(n('-'),Jn)) * dsi(1) + inner(va('-'), cross(n('-'),Jn)) * dsi(2)

a = assemble(lhs)
b = assemble(rhs)


solve(a, A.vector(), b)

VL = VectorFunctionSpace(mesh, "Lagrange", 1)
#HL = Function(VL)
(As, p) = split(A)
B = rot(As)
AL = project(As, VL)
BL = project(B, VL)
plot(As,title="Potenziale magnetico vettoriale A")
plot(B,title="Campo magnetico B=rot(A)")
#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
#plot(HL,title="Campo magnetico B=rot(A) proiettato")
embed()
interactive()
