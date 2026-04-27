from dolfin import *
import numpy
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
Out = SubMesh(mesh, subdomains, 3)
Mid = SubMesh(mesh, subdomains, 2)
Int = SubMesh(mesh, subdomains, 1)
#plot(Int)
#plot(Mid)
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
V0= FunctionSpace(mesh,'DG', 0)
V1= VectorFunctionSpace(mesh,'DG', 0)
VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
VM = VN * VL
n = FacetNormal(mesh)

mu=Function(V0)
mu0=4*pi*0.0000001#permeabilita' nel vuoto
mur=1000#suscettivita'
mu1=mur*mu0#permeabilita' nel magnete
J= Constant([0., 0., 1000000000000])#corrente per unita' di linea

mu_val=[0,mu1,mu0,mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)


#costruisco il campo di magnetizzazione permanente
mr=Function(V1)
br=1.43
mrt=br/mu1
mr0=[0,0,0,0]
mr1=[0,0,0,0]
mr2=[0,0,0,0]
for cell_no in range(len(subdomains.array())):
    subdomain_no = subdomains.array()[cell_no]
    mr.vector()[cell_no*3] = mr0[subdomain_no] 
    mr.vector()[cell_no*3+1] = mr1[subdomain_no] 
    mr.vector()[cell_no*3+2] = mr2[subdomain_no] 
    
    
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)
lhs = (inner(rot(ua), rot(va))/mu +\
       inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
rhs =  inner(rot(va),mr)* dx() +\
      inner(va('+'), cross(n('+'),J)) * dsi(7) +\
      inner(va('+'), cross(n('+'),J)) * dsi(8)
a = assemble(lhs)
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B , VV)
fid = File("B.pvd")
fid << BL
H=B/mu-mr
#HL=project(B,VV)
#plot(rot(B),title="rotB")
#plot(rot(H),title="rotH")
#plot(rot(BL),title="rotBL")
#plot(rot(HL),title="rotHL")
#interactive()
#exit()
#Costruisco una identita' 3x3
dim=B.geometric_dimension()
I=Identity(dim)

#Calcolo il tensore degli sforzi
T=outer(B,B)/mu-outer(B,mr)-outer(mr,B)-(inner(B,B)/2/mu-inner(B,mr))*I


xv=Constant([1,0,0])
yv=Constant([0,1,0])
zv=Constant([0,0,1])
#f e' la sua divergenza
Fxtot=assemble(inner(xv,T('+')*n('+')) * (dsi(1)+dsi(2)+dsi(3)+dsi(4)))
Fytot=assemble(inner(yv,T('+')*n('+')) * (dsi(1)+dsi(2)+dsi(3)+dsi(4)))
Fztot=assemble(inner(zv,T('+')*n('+')) * (dsi(1)+dsi(2)+dsi(3)+dsi(4)))
print('Fx=', Fxtot)
print('Fy=', Fytot)
print('Fz=', Fztot)
#fid << AL
#plot(Be)
#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
#plot(HL,title="Campo magnetico B=rot(A) proiettato")
#interactive()
