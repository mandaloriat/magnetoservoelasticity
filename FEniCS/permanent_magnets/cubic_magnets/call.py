from dolfin import *
import numpy


mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
Int1 = SubMesh(mesh, subdomains,  1)
Int2 = SubMesh(mesh, subdomains,  2)
Mid1 = SubMesh(mesh, subdomains,  3)
Mid2 = SubMesh(mesh, subdomains,  4)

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
mu_val=[0,mu1,mu1,mu0, mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)

xv=Constant([1,0,0])
yv=Constant([0,1,0])
zv=Constant([0,0,1])

#costruisco il campo di magnetizzazione permanente
mr1=Function(V1)
br=1.43
mrt=br/mu1

mr_0=[0, mrt, 0, 0, 0]
mr_1=[0, 0, 0, 0, 0]
mr_2=[0, 0, 0, 0, 0]

for cell_no in range(len(subdomains.array())):
    subdomain_no = subdomains.array()[cell_no]
    mr1.vector()[cell_no*3] = mr_0[subdomain_no] 
    mr1.vector()[cell_no*3+1] = mr_1[subdomain_no] 
    mr1.vector()[cell_no*3+2] = mr_2[subdomain_no] 
    

mr_0=[0, 0, -mrt, 0, 0]

mr2=Function(V1)
for cell_no in range(len(subdomains.array())):
    subdomain_no = subdomains.array()[cell_no]
    mr2.vector()[cell_no*3] = mr_0[subdomain_no] 
    mr2.vector()[cell_no*3+1] = mr_1[subdomain_no] 
    mr2.vector()[cell_no*3+2] = mr_2[subdomain_no] 
    
    
mr_0=[0, mrt, -mrt, 0, 0]

mr=Function(V1)
for cell_no in range(len(subdomains.array())):
    subdomain_no = subdomains.array()[cell_no]
    mr.vector()[cell_no*3] = mr_0[subdomain_no] 
    mr.vector()[cell_no*3+1] = mr_1[subdomain_no] 
    mr.vector()[cell_no*3+2] = mr_2[subdomain_no] 

v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)
lhs = (inner(rot(ua), rot(va))/mu +\
       inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
a = assemble(lhs)


#calcolo il campo dovuto alla magnetizzazione del primo magnete
#rhs = inner(rot(va),mr1)* dx()
#b = assemble(rhs)
#solve(a, A.vector(), b)
#(As, p) = split(A)
#B1 = rot(As)
#BL1=project(B1 , VV)
#fid = File("B1.pvd")
#fid << BL1


#calcolo il campo dovuto alla magnetizzazione del secondo magnete
#rhs = inner(rot(va),mr2)* dx()
#b = assemble(rhs)
#solve(a, A.vector(), b)
#(As, p) = split(A)
#B2 = rot(As)
#BL2=project(B2 , VV)
#fid = File("B2.pvd")
#fid << BL2


#invece calcolando il problema completo
rhs = inner(rot(va),mr)* dx()
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B , VV)
fid = File("Btot.pvd")
fid << BL

#H1=B1/mu-mr1
#H2=B2/mu-mr2
H=B/mu-mr




#Forza totale (metodo delle cariche)
rho=mu*mr
fch=jump(rho,n)*avg(H)
fch1x=assemble(inner(xv,fch)*(dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)))
fch1y=assemble(inner(yv,fch)*(dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)))
fch1z=assemble(inner(zv,fch)*(dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)))
fch2x=assemble(inner(xv,fch)*(dsi(7)+dsi(8)+dsi(9)+dsi(10)+dsi(11)+dsi(12)))
fch2y=assemble(inner(yv,fch)*(dsi(7)+dsi(8)+dsi(9)+dsi(10)+dsi(11)+dsi(12)))
fch2z=assemble(inner(zv,fch)*(dsi(7)+dsi(8)+dsi(9)+dsi(10)+dsi(11)+dsi(12)))
print('Charges')
print('F1x', fch1x)
print('F1y', fch1y)
print('F1z', fch1z)
print('F2x', fch2x)
print('F2y', fch2y)
print('F2z', fch2z)



#Forza totale (metodo delle correnti)
js=-cross(n('+'),jump(mr))
fcu=cross(js,avg(B))
fcu1x=assemble(inner(xv,fcu)*(dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)))
fcu1y=assemble(inner(yv,fcu)*(dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)))
fcu1z=assemble(inner(zv,fcu)*(dsi(1)+dsi(2)+dsi(3)+dsi(4)+dsi(5)+dsi(6)))
fcu2x=assemble(inner(xv,fcu)*(dsi(7)+dsi(8)+dsi(9)+dsi(10)+dsi(11)+dsi(12)))
fcu2y=assemble(inner(yv,fcu)*(dsi(7)+dsi(8)+dsi(9)+dsi(10)+dsi(11)+dsi(12)))
fcu2z=assemble(inner(zv,fcu)*(dsi(7)+dsi(8)+dsi(9)+dsi(10)+dsi(11)+dsi(12)))
print('Currents')
print('F1x', fcu1x)
print('F1y', fcu1y)
print('F1z', fcu1z)
print('F2x', fcu2x)
print('F2y', fcu2y)
print('F2z', fcu2z)