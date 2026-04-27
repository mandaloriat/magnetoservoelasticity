from dolfin import *
import numpy
from math import sin, cos
dolfin.set_log_active(True)
dolfin.set_log_level(1)
with open('DATA/tempoffsetdata.dat') as fid:
	offset = map(float, fid)
offset=offset[0]*0.001
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
Pistil = SubMesh(mesh, subdomains,  1)
Petal1 = SubMesh(mesh, subdomains,  2)
Petal2 = SubMesh(mesh, subdomains,  3)
Petal3 = SubMesh(mesh, subdomains,  4)
Petal4 = SubMesh(mesh, subdomains,  5)
Petal5 = SubMesh(mesh, subdomains,  6)
Petal6 = SubMesh(mesh, subdomains,  7)
Petal7 = SubMesh(mesh, subdomains,  8)
Petal8 = SubMesh(mesh, subdomains,  9)
Bias   = SubMesh(mesh, subdomains, 10)
Ext    = SubMesh(mesh, subdomains, 11)
Bndry  = SubMesh(mesh, subdomains, 12)
shell = CellFunction("size_t", mesh, 0)
shell.array()[subdomains.array()==1] = 1
shell.array()[subdomains.array()==2] = 1
shell.array()[subdomains.array()==3] = 1
shell.array()[subdomains.array()==4] = 1
shell.array()[subdomains.array()==5] = 1
shell.array()[subdomains.array()==6] = 1
shell.array()[subdomains.array()==7] = 1
shell.array()[subdomains.array()==8] = 1
shell.array()[subdomains.array()==9] = 1
Shell = SubMesh(mesh, shell, 1)
#plot(Pistil)
#plot(Petal1)
#plot(Petal2)
#plot(Petal3)
#plot(Petal4)
#plot(Petal5)
#plot(Petal6)
#plot(Petal7)
#plot(Petal8)
#plot(Bias)
#plot(Ext)
#plot(Shell)
#interactive()
#exit()
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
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
mu1=1.05*mu0
mu_val=[0, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu0, mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)
#costruisco il campo di magnetizzazione permanente
br=1.43
br2=1.17
mrt=br/mu0
mrt2=br2/mu0
cos225=cos(22.5*pi/180)*mrt
sin225=sin(22.5*pi/180)*mrt
mr0=[0, 0, -cos225, -cos225, -sin225, sin225, cos225, cos225, sin225, -sin225, 0, 0, 0]
mr1=[0, 0, sin225, -sin225, -cos225, -cos225, -sin225, sin225, cos225, cos225, 0, 0, 0]
mr2=[0, mrt, 0, 0, 0, 0, 0, 0, 0, 0, -mrt2, 0, 0]
mr=Function(V1)
mr.vector()[0:len(mr.vector())-2:3] = numpy.choose(help, mr0)
mr.vector()[1:len(mr.vector())-1:3] = numpy.choose(help, mr1)
mr.vector()[2:len(mr.vector()):3] = numpy.choose(help, mr2)
#plot(mr)
#interactive()
#BCS########
  
def BC(x, on_boundary):
    return  on_boundary

#sistema
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)

lhs = (inner(rot(ua), rot(va)) /mu +\
	inner(grad(vp), ua) + inner(va, grad(up)) )*dx()
a = assemble(lhs)
rhs = rhs = inner(rot(va),mr)* dx()
b = assemble(rhs)
boundary_parts = MeshFunction("size_t", mesh, mesh.topology().dim()-1)
bcs = DirichletBC(VM, [0., 0., 0., 0.], BC)
bcs.apply(a, b)
solve(a, A.vector(), b, "gmres", "ilu")
##solve(a, A.vector(), b, "gmres", "jacobi")
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
#BL=project(B,VV)
#fid = File("Bwithoutboundary.pvd")
#fid << BL
h=B/mu-mr
Br=mu*mr
#plot(As)
#plot(B)
#interactive()
#exit()


### calcolo le forze

#(metodo di Maxwell)
T=outer(B,B)/mu-Identity(3)*inner(B,B)/mu/2

class Submesh1(SubDomain):
    def inside(self, x, on_boundary):
        return  pow(x[0],2)+pow(x[1],2)<pow(0.0084,2) and \
		x[2] < 0.0045 and x[2] > -0.0045
class Submesh2(SubDomain):
    def inside(self, x, on_boundary):
        return  pow(x[0],2)+pow(x[1],2)<pow(0.0040,2) and \
		x[2] < -offset-0.002+0.0025 and x[2] > -offset-0.002-0.0025
submesh1=Submesh1()
submesh2=Submesh2()
markers = CellFunction("size_t", mesh)
markers.set_all(0)
submesh1.mark(markers, 1)
submesh2.mark(markers, 2)
Dom1 = SubMesh(mesh, markers,  1)
Dom2 = SubMesh(mesh, markers,  2)
#plot(Dom1)
#plot(Dom2)
#interactive()
ds1 = Measure("ds", domain=Dom1)
ds2 = Measure("ds", domain=Dom2)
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

#(metodo PLV)
W=inner((B-Br),(B-Br))/2/mu

#energia iniziale
Wi=assemble(W*dx())
ds=1e-7
#sposto lungo x lo shell-magnet
help=Shell.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [ds , 0. , 0.]

Wf=assemble(W*dx())
dW=Wf-Wi
F1x=-dW/ds

#torno indietro e lo sposto lungo y
help=Shell.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [-ds , ds , 0.]

Wf=assemble(W*dx())
dW=Wf-Wi
F1y=-dW/ds

#torno indietro e lo sposto lungo z
help=Shell.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , -ds , ds]

Wf=assemble(W*dx())
dW=Wf-Wi
F1z=-dW/ds

#torno indietro
help=Shell.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , 0. , -ds]

#sposto lungo x il bias-magnet
help=Bias.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [ds , 0. , 0.]

Wf=assemble(W*dx())
dW=Wf-Wi
F2x=-dW/ds

#torno indietro e lo sposto lungo y
help=Bias.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [-ds , ds , 0.]

Wf=assemble(W*dx())
dW=Wf-Wi
F2y=-dW/ds

#torno indietro e lo sposto lungo z
help=Bias.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , -ds , ds]

Wf=assemble(W*dx())
dW=Wf-Wi
F2z=-dW/ds

#torno indietro
help=Bias.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , 0. , -ds]

### stampo i risultati

with open('DATA/DATAdatacollection.dat', 'a') as fid3:
	fid3.write("%.4f\n" %offset)
	fid3.write("Maxwell\n")
	fid3.write("fmax1xa %.10f\n" % fmax1xa)
	fid3.write("fmax2xa %.10f\n" % fmax2xa)
	fid3.write("fmax1ya %.10f\n" % fmax1ya)
	fid3.write("fmax2ya %.10f\n" % fmax2ya)
	fid3.write("fmax1za %.10f\n" % fmax1za)
	fid3.write("fmax2za %.10f\n" % fmax2za)
	fid3.write("PVW\n")
	fid3.write("F1x %.10f\n" % F1x)
	fid3.write("F2x %.10f\n" % F2x)
	fid3.write("F1y %.10f\n" % F1y)
	fid3.write("F2y %.10f\n" % F2y)
	fid3.write("F1z %.10f\n" % F1z)
	fid3.write("F2z %.10f\n" % F2z)