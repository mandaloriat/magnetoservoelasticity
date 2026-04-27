from dolfin import *
import numpy
from IPython import embed
dolfin.set_log_active(True)
dolfin.set_log_level(1)

mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
Int1 = SubMesh(mesh, subdomains,  1)
Int2 = SubMesh(mesh, subdomains,  2)
Ext  = SubMesh(mesh, subdomains,  3)
Bdry = SubMesh(mesh, subdomains,  4)
#plot(Int1)
#plot(Int2)
#plot(Ext)
#plot(Bdry)
#interactive()
#exit()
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
VR = FunctionSpace(mesh, "R", 0)
VM = VN * VL
n = FacetNormal(mesh)

#costruisco il campo di mu
mu=Function(V0)
mu0=4*pi*1e-7#permeabilita' nel vuoto
mu_val=[mu0,mu0,mu0,mu0, mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)
#costruisco il campo di magnetizzazione permanente (in questo esercizio e' nullo)
mr_0=[0, 0, 0, 0, 0]
mr_1=[0, 0, 0, 0, 0]
mr_2=[0, 0, 0, 0, 0]
mr=Function(V1)
mr.vector()[0:len(mr.vector())-2:3] = numpy.choose(help, mr_0)
mr.vector()[1:len(mr.vector())-1:3] = numpy.choose(help, mr_1)
mr.vector()[2:len(mr.vector()):3] = numpy.choose(help, mr_2)

#BCS########
  
def BC(x, on_boundary):
    return  on_boundary

#correnti
j1=100000000
j2=j1
J1=Constant([0,0,j1])
J2=Constant([0,0,j2])

#sistema
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)

lhs = (inner(rot(ua), rot(va)) /mu +\
	inner(grad(vp), ua) + inner(va, grad(up)) )*dx()
a = assemble(lhs)
rhs = inner(va,J1)*dx(1) + inner(va,J2)*dx(2)
b = assemble(rhs)
boundary_parts = MeshFunction("size_t", mesh, mesh.topology().dim()-1)
bcs = DirichletBC(VM, [0., 0., 0., 0.], BC)
bcs.apply(a, b)
solve(a, A.vector(), b, "gmres", "ilu")
#solve(a, A.vector(), b, "gmres", "jacobi")
#solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B,VV)
fid = File("Bwithoutboundary.pvd")
fid << BL
h=B/mu-mr
Br=mu*mr
#plot(As)
#plot(B)
#interactive()
#exit()


#Forza totale (metodo di Maxwell)###################
T=outer(B,B)/mu-Identity(3)*inner(B,B)/mu/2

class Submesh1(SubDomain):
    def inside(self, x, on_boundary):
        return  pow(x[0]-1.,2)+pow(x[1],2)<pow(.8,2) and \
		x[2] < 5.5 and x[2] > -5.5
class Submesh2(SubDomain):
    def inside(self, x, on_boundary):
        return  pow(x[0]+1.,2)+pow(x[1],2)<pow(.8,2) and \
		x[2] < 5.5 and x[2] > -5.5
submesh1=Submesh1()
submesh2=Submesh2()
markers = CellFunction("size_t", mesh)
markers.set_all(0)
submesh1.mark(markers, 1)
submesh2.mark(markers, 2)
Dom1 = SubMesh(mesh, markers,  1)
Dom2 = SubMesh(mesh, markers,  2)
ds1 = Measure("ds", domain=Dom1)
ds2 = Measure("ds", domain=Dom2)
plot(Dom1)
plot(Dom2)
interactive()
n1=FacetNormal(Dom1)
n2=FacetNormal(Dom2)
T1=T*n1
T2=T*n2

fmax1xa=assemble(T1[0]*ds1())
fmax1ya=assemble(T1[1]*ds1())
fmax1za=assemble(T1[2]*ds1())
fmax2xa=assemble(T2[0]*ds2())
fmax2ya=assemble(T2[1]*ds2())
fmax2za=assemble(T2[2]*ds2())


#Forza totale (metodo PLV)
W=inner((B-Br),(B-Br))/2/mu

#energia iniziale
Wi=assemble(W*dx())

ds=1e-7

#sposto lungo x il primo filo
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [ds , 0. , 0.]

Wf=assemble(W*dx())
dW=Wf-Wi
F1x=-dW/ds


#torno indietro e lo sposto lungo y
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [-ds , ds , 0.]

Wf=assemble(W*dx())

dW=Wf-Wi
F1y=-dW/ds


#torno indietro e lo sposto lungo z
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , -ds , ds]

Wf=assemble(W*dx())

dW=Wf-Wi
F1z=-dW/ds

#torno indietro
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , 0. , -ds]


#sposto lungo x il secondo filo
help=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [ds , 0. , 0.]

Wf=assemble(W*dx())

dW=Wf-Wi
F2x=-dW/ds


#torno indietro e lo sposto lungo y
help=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [-ds , ds , 0.]

Wf=assemble(W*dx())

dW=Wf-Wi
F2y=-dW/ds


#torno indietro e lo sposto lungo z
help=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , -ds , ds]

Wf=assemble(W*dx())

dW=Wf-Wi
F2z=-dW/ds

#torno indietro
help=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , 0. , -ds]


F1clx=assemble(cross(J1,B)[0]*dx(1))
F2clx=assemble(cross(J2,B)[0]*dx(2))
F1cly=assemble(cross(J1,B)[1]*dx(1))
F2cly=assemble(cross(J2,B)[1]*dx(2))
F1clz=assemble(cross(J1,B)[2]*dx(1))
F2clz=assemble(cross(J2,B)[2]*dx(2))
i1=j1*pi*0.035*0.035
i2=j2*pi*0.035*0.035

print('Maxwell')

print('F1x', fmax1xa)
print('F2x', fmax2xa)
print('F1z', fmax1ya)
print('F2z', fmax2ya)
print('F1z', fmax1za)
print('F2z', fmax2za)

print('PVW')

print("Fx1", F1x)
print("Fx2", F2x)
print("Fy1", F1y)
print("Fy2", F2y)
print("Fz1", F1z)
print("Fz2", F2z)

print('classic')

print('Fx1', F1clx)
print('Fx2', F2clx)
print('Fy1', F1cly)
print('Fy2', F2cly)
print('Fz1', F1clz)
print('Fz2', F2clz)

print('Teoric')

print('Fx', i1*i2*mu0/pi/2/2*10)
#plot(As)
#plot(B)
#interactive()