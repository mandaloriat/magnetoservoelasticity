from dolfin import *
import numpy
from IPython import embed
dolfin.set_log_active(True)
dolfin.set_log_level(1)

mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
Int = SubMesh(mesh, subdomains,  2)
Ext = SubMesh(mesh, subdomains,  1)
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
VM = VN * VL
n = FacetNormal(mesh)
#costruisco il campo di mu
mu=Function(V0)
mu0=4*pi*1e-7#permeabilita' nel vuoto
mu_val=[mu0,mu0,mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)
#costruisco il campo di magnetizzazione permanente (in questo esercizio e' nullo)
mr_0=[0, 0, 0]
mr_1=[0, 0, 0]
mr_2=[0, 0, 0]
mr=Function(V1)
mr.vector()[0:len(mr.vector())-2:3] = numpy.choose(help, mr_0)
mr.vector()[1:len(mr.vector())-1:3] = numpy.choose(help, mr_1)
mr.vector()[2:len(mr.vector()):3] = numpy.choose(help, mr_2)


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
a = assemble(lhs)
rhs = inner(jump(va),Js)*(dsi(3)+dsi(4))
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B,VV)
fid = File("Bs.pvd")
fid << BL

