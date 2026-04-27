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
print "Number of vertices: ", mesh.num_vertices()
print "Number of facets: ", mesh.num_facets()
print "Number of cells: ", mesh.num_cells()
dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
VQ = VectorFunctionSpace(mesh, "Quadrature", 2, 7)
VR = FunctionSpace(mesh, "R", 0)
VM = VN * VL
VD = FunctionSpace(mesh, "BDM", 1)
V  = VN * VD
n = FacetNormal(mesh)

BJMcode = '''
#include <cmath>
namespace dolfin {
class BJMclass : public Expression
{
public:

    std::shared_ptr<MeshFunction<std::size_t> > cell_data;
    double ra, rb, order;
    int domain_id;

    BJMclass() : Expression(7) {}

void eval(Array<double>& values, const Array<double>& x, const ufc::cell& c) const {
    assert(cell_data);
    const Cell cell(*cell_data->mesh(), c.index);
    if ((*cell_data)[cell.index()] == domain_id) {
        double R = std::sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
        double R2 = std::sqrt(x[0]*x[0] + x[1]*x[1]);
        double ct = x[0] / R2;
        double st = x[1] / R2;
        double cf = x[2] / R;
        double sf = R2 / R;
        double Rsur = (R/ra) * std::pow((rb-R)/(rb-ra), order);
        double Rr = std::pow((rb-R) / (rb-ra), order) / (order*ra) * (rb - R);
	double Xx = Rr*std::pow(ct*sf,2)+(std::pow(st,2)+std::pow(ct*cf,2))*Rsur;
        double Xy=Rr*ct*st*std::pow(sf,2)+(std::pow(cf,2)-1)*ct*st*Rsur;
	double Xz=ct*cf*sf*(Rr-Rsur);
	double Yy=Rr*std::pow(st*sf,2)+(std::pow(ct,2)+std::pow(st*cf,2))*Rsur;
	double Yz=st*cf*sf*(Rr-Rsur);
	double Zz=Rr*std::pow(cf,2)+std::pow(sf,2)*Rsur;
	double J= Rr * Rsur * Rsur;
	values[0] = Xx;
	values[1] = Xy;
	values[2] = Xz;
	values[3] = Yy;
	values[4] = Yz;
	values[5] = Zz;
	values[6] = J;
    }else{
	values[0] = 1.;
	values[1] = 0.;
	values[2] = 0.;
	values[3] = 1.;
	values[4] = 0.;
	values[5] = 1.;
	values[6] = 1.;
    }
  }
};
}
'''

BJME = Expression(BJMcode)
BJME.cell_data = subdomains
BJME.ra = 10.
BJME.rb = 12.
BJME.order = 4. 
BJME.domain_id = 4
BJM = Function(VQ)
BJM.interpolate(BJME)
#plot(BJM[0])
#plot(BJM[1])
#plot(BJM[2])
#plot(BJM[3])
#plot(BJM[4])
#plot(BJM[5])
#plot(BJM[6])
#interactive()
#fid0 = File("BJM0.pvd")
#fid0 << project(BJM[0],V0)
#fid1 = File("BJM1.pvd")
#fid1 << project(BJM[1],V0)
#fid2 = File("BJM2.pvd")
#fid2 << project(BJM[2],V0)
#fid3 = File("BJM3.pvd")
#fid3 << project(BJM[3],V0)
#fid4 = File("BJM4.pvd")
#fid4 << project(BJM[4],V0)
#fid5 = File("BJM5.pvd")
#fid5 << project(BJM[5],V0)
#fid6 = File("BJM6.pvd")
#fid6 << project(BJM[6],V0)
#exit()

def BoundaryJacobian():
	"Calls Jacobian of boundary transformation"
	J=BJM[6]
	return J
def BoundaryRotor(u):
	"Calls rotor following boundary transformation"
	Xx = BJM[0]
	Xy = BJM[1]
	Xz = BJM[2]
	Yy = BJM[3]
	Yz = BJM[4]
	Zz = BJM[5]
	aX = grad(u)[0,0]
	aY = grad(u)[0,1]
	aZ = grad(u)[0,2]
	bX = grad(u)[1,0]
	bY = grad(u)[1,1]
	bZ = grad(u)[1,2]
	cX = grad(u)[2,0]
	cY = grad(u)[2,1]
	cZ = grad(u)[2,2]
	rotnew = as_vector([\
		       cX*Xy+cY*Yy+cZ*Yz-(bX*Xz+bY*Yz+bZ*Zz),\
		       aX*Xz+aY*Yz+aZ*Zz-(cX*Xx+cY*Xy+cZ*Xz),\
		       bX*Xx+bY*Xy+bZ*Xz-(aX*Xy+aY*Yy+aZ*Yz)])
	return rotnew
def BoundaryGrad(u):
	"Calls Gradient following boundary transformation"
	Xx = BJM[0]
	Xy = BJM[1]
	Xz = BJM[2]
	Yy = BJM[3]
	Yz = BJM[4]
	Zz = BJM[5]
	G=as_tensor([[Xx , Xy , Xz],\
		     [Xy , Yy , Yz],\
		     [Xz , Yz , Zz]])
	return G*grad(u)
def BoundaryDiv(u):
	"Calls divergence following boundary transformation"
	return BoundaryGrad(u)[0,0]+BoundaryGrad(u)[1,1]+BoundaryGrad(u)[2,2]
#costruisco il campo di mu
mu=Function(V0)
mu0=4*pi*1e-7#permeabilita' nel vuoto
mu_val=[mu0, mu0, mu0, mu0, mu0, mu0, mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)
#costruisco il campo di magnetizzazione permanente (in questo esercizio e' nullo)
mr_0=[0, 0, 0, 0, 0, 0, 0]
mr_1=[0, 0, 0, 0, 0, 0, 0]
mr_2=[0, 0, 0, 0, 0, 0, 0]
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
#v = TestFunction(VM)
#u = TrialFunction(VM)
#(va, vp) = split(v)
#(ua, up) =split(u)
#A = Function(VM)

#lhs = (inner(BoundaryRotor(ua), BoundaryRotor(va)) /mu +\
	#inner(BoundaryGrad(vp), ua) + inner(va, BoundaryGrad(up)) )\
	  #/BoundaryJacobian()*dx()
#a = assemble(lhs)
#rhs = inner(va,J1)*dx(1) + inner(va,J2)*dx(2)
#b = assemble(rhs)
v = TestFunction(V)
u = TrialFunction(V)
(dh, db) = split(v)
(h, b)    = split(u)
A = Function(V)
Br=mu*mr

lhs = (inner(BoundaryRotor(dh), h) +\
	  inner(db,mu*h-b))/BoundaryJacobian()*dx()
a = assemble(lhs)
rhs = inner(dh,J1)/BoundaryJacobian()*dx(1) + inner(dh,J2)/BoundaryJacobian()*dx(2)+\
  inner(db,mu*mr)/BoundaryJacobian()*dx()
b = assemble(rhs)
boundary_parts = MeshFunction("size_t", mesh, mesh.topology().dim()-1)
bcs = DirichletBC(V, [0., 0., 0., 0., 0., 0.], BC)
bcs.apply(a, b)
solve(a, A.vector(), b, "bicgstab", "hypre_amg")
#solve(a, A.vector(), b, "gmres", "jacobi")
#solve(a, A.vector(), b)
(h, B) = split(A)
#B = BoundaryRotor(As)
#BB=rot(As)
BB=B
#BL=project(B,VV)
#fid = File("Bwithboundary.pvd")
#fid << BL
#h=B/mu-mr
#plot(As)
plot(h)
plot(B)
interactive()
exit()



#Forza totale (metodo di Maxwell)###################
T=outer(BB,BB)/mu-Identity(3)*inner(BB,BB)/mu/2
fid = File("T.pvd")
fid << project(div(T),VV)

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
W=inner((B-Br),(B-Br))/2/mu/BoundaryJacobian()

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

print 'Maxwell'

print 'F1x' , fmax1xa
print 'F2x' , fmax2xa
print 'F1y' , fmax1ya
print 'F2y' , fmax2ya
print 'F1z' , fmax1za
print 'F2z' , fmax2za

print 'PVW'

print "Fx1" , F1x
print "Fx2" , F2x
print "Fy1" , F1y
print "Fy2" , F2y
print "Fz1" , F1z
print "Fz2" , F2z

print 'classic'

print 'Fx1' , F1clx
print 'Fx2' , F2clx
print 'Fy1' , F1cly
print 'Fy2' , F2cly
print 'Fz1' , F1clz
print 'Fz2' , F2clz

print 'Teoric'

print 'Fx', i1*i2*mu0/pi/2/2*10
plot(As)
plot(B)
interactive()
