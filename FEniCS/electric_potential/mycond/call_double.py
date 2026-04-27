from dolfin import *
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
#plot(boundaries)
Out = SubMesh(mesh, subdomains, 1)
Mid = SubMesh(mesh, subdomains, 2)
Int = SubMesh(mesh, subdomains, 3)
#plot(Int)
#plot(Mid)
#plot(Out)
#interactive()
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]
#interactive()
VL = FunctionSpace(mesh, "Lagrange", 1)
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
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
fid = File('E.pvd')
fid << EL
print('C')
print('Computed		vs		Teoric')
print(C , '		vs		', Ct)
print('E : ', sigma/eps)