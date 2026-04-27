from dolfin import *
from math import sin, cos
import numpy
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
Int  = SubMesh(mesh, subdomains,  1)
Mid1 = SubMesh(mesh, subdomains,  2)
Mid2 = SubMesh(mesh, subdomains,  3)
Mid3 = SubMesh(mesh, subdomains,  4)
Mid4 = SubMesh(mesh, subdomains,  5)
Mid5 = SubMesh(mesh, subdomains,  6)
Mid6 = SubMesh(mesh, subdomains,  7)
Mid7 = SubMesh(mesh, subdomains,  8)
Mid8 = SubMesh(mesh, subdomains,  9)
Out1  = SubMesh(mesh, subdomains, 10)
Out2  = SubMesh(mesh, subdomains, 11)

#plot(Int)
#plot(Mid1)
#plot(Mid2)
#plot(Mid3)
#plot(Mid4)
#plot(Mid5)
#plot(Mid6)
#plot(Mid7)
#plot(Mid8)
#plot(Out1)
#plot(Out2)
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
mu_val=[0,mu1,mu1,mu1,mu1,mu1,mu1,mu1,mu1,mu1,mu0,mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)

xv=Constant([1,0,0])
yv=Constant([0,1,0])
zv=Constant([0,0,1])

#costruisco il campo di magnetizzazione permanente
mr=Function(V1)
br=1.43
mrt=br/mu1
cos225=cos(22.5*pi/180)*mrt
sin225=sin(22.5*pi/180)*mrt
mr0=[0,0,-cos225,-cos225,-sin225,sin225,cos225,cos225,sin225,-sin225,0,0,0]
mr1=[0,0,sin225,-sin225,-cos225,-cos225,-sin225,sin225,cos225,cos225,0,0,0]
mr2=[0,mrt,0,0,0,0,0,0,0,0,0,0]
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
rhs = inner(rot(va),mr)* dx() #+ inner(va('-'),cross(zv('-'),n('-'))) * (dsi(57)+dsi(58))
a = assemble(lhs)
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B , VV)
fid = File("B.pvd")
fid << BL

xv=Constant([1,0,0])
yv=Constant([0,1,0])
zv=Constant([0,0,1])
Fx=assemble(inner(xv('-'),cross(cross(zv('-'),n('-')),avg(B)))*(dsi(57)+dsi(58)))
Fy=assemble(inner(yv('-'),cross(cross(zv('-'),n('-')),avg(B)))*(dsi(57)+dsi(58)))
Fz=assemble(inner(zv('-'),cross(cross(zv('-'),n('-')),avg(B)))*(dsi(57)+dsi(58)))
print('Fx = ', Fx)
print('Fy = ', Fy)
print('Fz = ', Fz)

H=B/mu-mr

#Fx=inner(xv('-'),cross(cross(mr('-'),n('-')),B('-'))+cross(cross(mr('+'),n('+')),B('+'))) * (dsi(41)+dsi(42)+\
#   dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)+dsi(7)+dsi(8)+dsi(9)+dsi(10)+\
#   dsi(11)+dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
#   dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)+dsi(28)+dsi(29)+dsi(30)+\
#   dsi(31)+dsi(32)+dsi(33)+dsi(34)+dsi(35)+dsi(36)+dsi(37)+dsi(38)+dsi(39)+dsi(40))
#Fy=inner(yv('-'),cross(cross(mr('-'),n('-')),B('-'))+cross(cross(mr('+'),n('+')),B('+'))) * (dsi(41)+dsi(42)+\
#   dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)+dsi(7)+dsi(8)+dsi(9)+dsi(10)+\
#   dsi(11)+dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
#   dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)+dsi(28)+dsi(29)+dsi(30)+\
#   dsi(31)+dsi(32)+dsi(33)+dsi(34)+dsi(35)+dsi(36)+dsi(37)+dsi(38)+dsi(39)+dsi(40))
#Fz=inner(zv('-'),cross(cross(mr('-'),n('-')),B('-'))+cross(cross(mr('+'),n('+')),B('+'))) * (dsi(41)+dsi(42)+\
#   dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)+dsi(7)+dsi(8)+dsi(9)+dsi(10)+\
#   dsi(11)+dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
#   dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)+dsi(28)+dsi(29)+dsi(30)+\
#   dsi(31)+dsi(32)+dsi(33)+dsi(34)+dsi(35)+dsi(36)+dsi(37)+dsi(38)+dsi(39)+dsi(40))



#Fx=inner(xv('-'),cross(cross(n('-'),jump(H)),avg(B))) * (dsi(41)+dsi(42)+\
#   dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)+dsi(7)+dsi(8)+dsi(9)+dsi(10)+\
#   dsi(11)+dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
#   dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)+dsi(28)+dsi(29)+dsi(30)+\
#   dsi(31)+dsi(32)+dsi(33)+dsi(34)+dsi(35)+dsi(36)+dsi(37)+dsi(38)+dsi(39)+dsi(40))
#Fy=inner(yv('-'),cross(cross(n('-'),jump(H)),avg(B))) * (dsi(41)+dsi(42)+\
#   dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)+dsi(7)+dsi(8)+dsi(9)+dsi(10)+\
#   dsi(11)+dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
#   dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)+dsi(28)+dsi(29)+dsi(30)+\
#   dsi(31)+dsi(32)+dsi(33)+dsi(34)+dsi(35)+dsi(36)+dsi(37)+dsi(38)+dsi(39)+dsi(40))
#Fz=inner(zv('-'),cross(cross(n('-'),jump(H)),avg(B))) * (dsi(41)+dsi(42)+\
#   dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)+dsi(7)+dsi(8)+dsi(9)+dsi(10)+\
#   dsi(11)+dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
#   dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)+dsi(28)+dsi(29)+dsi(30)+\
#   dsi(31)+dsi(32)+dsi(33)+dsi(34)+dsi(35)+dsi(36)+dsi(37)+dsi(38)+dsi(39)+dsi(40))
#Fx=assemble(Fx)
#Fy=assemble(Fy)
#Fz=assemble(Fz)

#Costruisco una identita' 3x3
dim=B.geometric_dimension()
I=Identity(dim)

#Calcolo il tensore degli sforzi
T=(outer(B,B)-0.5*inner(B,B)*I)/mu

#f e' la sua divergenza
Fx=assemble(inner(xv('+'),T('+')*n('+')) * (dsi(9)+dsi(10)+dsi(11)+dsi(12)+\
					  dsi(13)+dsi(14)+dsi(15)+dsi(16)+\
					  dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
					  dsi(21)+dsi(22)+dsi(23)+dsi(24)+\
					  dsi(25)+dsi(26)+dsi(27)+dsi(28)+\
					  dsi(29)+dsi(30)+dsi(31)+dsi(32)+\
					  dsi(41)+dsi(429)))
Fy=assemble(inner(yv('+'),T('+')*n('+')) * (dsi(9)+dsi(10)+dsi(11)+dsi(12)+\
					  dsi(13)+dsi(14)+dsi(15)+dsi(16)+\
					  dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
					  dsi(21)+dsi(22)+dsi(23)+dsi(24)+\
					  dsi(25)+dsi(26)+dsi(27)+dsi(28)+\
					  dsi(29)+dsi(30)+dsi(31)+dsi(32)+\
					  dsi(41)+dsi(429)))
Fz=assemble(inner(zv('+'),T('+')*n('+')) * (dsi(9)+dsi(10)+dsi(11)+dsi(12)+\
					  dsi(13)+dsi(14)+dsi(15)+dsi(16)+\
					  dsi(17)+dsi(18)+dsi(19)+dsi(20)+\
					  dsi(21)+dsi(22)+dsi(23)+dsi(24)+\
					  dsi(25)+dsi(26)+dsi(27)+dsi(28)+\
					  dsi(29)+dsi(30)+dsi(31)+dsi(32)+\
					  dsi(41)+dsi(429)))

print('Fx=', Fx)
print('Fy=', Fy)
print('Fz=', Fz)
