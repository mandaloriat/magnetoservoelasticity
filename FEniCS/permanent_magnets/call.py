from dolfin import *
from math import sin, cos
import numpy
mesh = Mesh("mesh1.xml")
subdomains = MeshFunction("size_t", mesh, "mesh1_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh1_facet_region.xml")
Int  = SubMesh(mesh, subdomains,  1)
Mid1 = SubMesh(mesh, subdomains,  2)
Mid2 = SubMesh(mesh, subdomains,  3)
Mid3 = SubMesh(mesh, subdomains,  4)
Mid4 = SubMesh(mesh, subdomains,  5)
Mid5 = SubMesh(mesh, subdomains,  6)
Mid6 = SubMesh(mesh, subdomains,  7)
Mid7 = SubMesh(mesh, subdomains,  8)
Mid8 = SubMesh(mesh, subdomains,  9)
Out  = SubMesh(mesh, subdomains, 10)
#plot(Int)
#plot(Mid1)
#plot(Mid2)
#plot(Mid3)
#plot(Mid4)
#plot(Mid5)
#plot(Mid6)
#plot(Mid7)
#plot(Mid8)
#plot(Out)
#interactive()
#exit()
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]
#interactive()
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
murel=1.05#suscettivita'
mu1=murel*mu0#permeabilita' nel magnete
mu_val=[0,mu1,mu1,mu1,mu1,mu1,mu1,mu1,mu1,mu1,mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)



#costruisco il campo di magnetizzazione permanente
mr=Function(V1)
br=1.43
mrt=br/mu0
cos225=cos(22.5*pi/180)*mrt
sin225=sin(22.5*pi/180)*mrt
mr0=[0,0,-cos225,-cos225,-sin225,sin225,cos225,cos225,sin225,-sin225,0,0]
mr1=[0,0,sin225,-sin225,-cos225,-cos225,-sin225,sin225,cos225,cos225,0,0]
mr2=[0,mrt,0,0,0,0,0,0,0,0,0]
for cell_no in range(len(subdomains.array())):
    subdomain_no = subdomains.array()[cell_no]
    mr.vector()[cell_no*3] = mr0[subdomain_no] 
    mr.vector()[cell_no*3+1] = mr1[subdomain_no] 
    mr.vector()[cell_no*3+2] = mr2[subdomain_no] 
fid = File("mr.pvd")
fid << mr

v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)
lhs = (inner(rot(ua), rot(va))/mu +\
       inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
rhs = inner(rot(va),mr)* dx()
a = assemble(lhs)
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B , VV)
fid = File("B.pvd")
fid << BL

#Costruisco una identita' 3x3
dim=B.geometric_dimension()
I=Identity(dim)

#Calcolo il tensore degli sforzi
T=(outer(B,B)-0.5*inner(B,B)*I)/mu

#f e' la sua divergenza
ftemp=div(T)
f=project(ftemp , VV)
fid = File("f.pvd")
fid << f
#plot(HL,title="Campo magnetico B=rot(A) proiettato")
#interactive()