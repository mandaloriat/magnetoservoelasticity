from subprocess import call
#call(["python", "mesh_2fili_circle.py"])
from dolfin import *
import numpy
#from IPython import embed
#dolfin.set_log_active(True)
#dolfin.set_log_level(1)
#parameters['form_compiler']['quadrature_degree'] = 3 
#parameters['form_compiler']['representation'] = 'quadrature' 
mesh = Mesh("mesh2.xml")
subdomains = MeshFunction("size_t", mesh, "mesh2_domains.xml")
Int1 = SubMesh(mesh, subdomains,  1)
Int2 = SubMesh(mesh, subdomains,  2)
BoundaryMesh  = SubMesh(mesh, subdomains,  0)
dx = dx[subdomains]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VL = FunctionSpace(mesh, "Lagrange", 2)
VR = FunctionSpace(mesh, "R", 0)
VM = VL * VR
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
n = FacetNormal(mesh)

BJMcode = '''
#include <cmath>
namespace dolfin {
class BJMclass : public Expression
{
public:

    std::shared_ptr<MeshFunction<std::size_t> > cell_data;
    double ra, rb, order;

    BJMclass() : Expression(4) {}

void eval(Array<double>& values, const Array<double>& x, const ufc::cell& c) const {
    assert(cell_data);
    const Cell cell(*cell_data->mesh(), c.index);
    if ((*cell_data)[cell.index()] == 0) {
        double R = std::sqrt(x[0]*x[0] + x[1]*x[1]);
        double c = x[0] / R;
        double s = x[1] / R;
        double Rsur = (R/ra) * std::pow((rb-R)/(rb-ra), order);
        double Rr = std::pow((rb-R)/(rb-ra),order)*(rb-R)/ra/order;
        double Xx = Rr * c * c + s * s * Rsur;
        double Xy = c * s * (Rr - Rsur);
        double Yy = Rr * s * s + c * c * Rsur;
        double J = Rr * Rsur;
        values[0] = Xx;
        values[1] = Xy;
        values[2] = Yy;
        values[3] = J;
    }else {
        values[0] = 1.;
        values[1] = 0.;
        values[2] = 1.;
        values[3] = 1.;
    }
  }
};
}
'''

BJM = Expression(BJMcode)
BJM.cell_data = subdomains
BJM.ra = 10.
BJM.rb = 15.45
BJM.order = 2.
def BoundaryJacobian():
	"Calls Jacobian of boundary transformation"
	J=BJM[3]
	return J
def BoundaryRotor(u):
	"Calls rotor following boundary transformation"
	G=as_tensor([ [BJM[1] ,BJM[2]] , [-BJM[0] ,-BJM[1] ] ])
	return G*grad(u)
      
#costruisco il campo di mu
mu=Function(V0)
mu0=4*pi*1e-7#permeabilita' nel vuoto
mu_val=[mu0,mu0,mu0,mu0,mu0,mu0,mu0]
helpv = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(helpv, mu_val)
#costruisco il campo di magnetizzazione permanente (in questo esercizio e' nullo)
mr_0=[0, 0, 0, 0, 0, 0, 0]
mr_1=[0, 0, 0, 0, 0, 0, 0]
mr=Function(V1)
mr.vector()[0:len(mr.vector())-1:2] = numpy.choose(helpv, mr_0)
mr.vector()[1:len(mr.vector()):2] = numpy.choose(helpv, mr_1)

#sistema
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)
j1=1000000
j2=j1


#################RISOLVO##################
lhs = (inner(BoundaryRotor(ua),BoundaryRotor(va))/mu+vp*ua+va*up)/BoundaryJacobian()*dx()
a = assemble(lhs)
rhs = va*j1*dx(1) + va*j2*dx(2)
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)

#v = TestFunction(VV)
#u = TrialFunction(VV)
#lhs2=inner(u,v)*(dx(1)+dx(2)+dx(3)+dx(4)+dx(5)+dx(6))
#a2 = assemble(lhs2)
#rhs2=inner(v,rot(As))*(dx(1)+dx(2)+dx(3)+dx(4)+dx(5)+dx(6))#+\
     ##inner(v,BoundaryRotor(As))*dx(0)
#b2 = assemble(rhs2)
#B = Function(VV)
#solve(a2, B.vector(), b2)
B=BoundaryRotor(As)

fid = File("B2d2.pvd")
fid << project(B,VV)
h=B/mu-mr
Br=mu*mr


#Forza totale (metodo PLV)
#W=inner((B-Br),(B-Br))/2/mu
#BoundaryW=inner((BoundaryB-Br),(BoundaryB-Br))/2/mu/BoundaryJacobian()
W=inner((B-Br),(B-Br))/2/mu/BoundaryJacobian()
#energia iniziale
Wi=assemble(W*dx())

dl=1e-5

#sposto lungo x il primo filo
helpv=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[helpv] += [dl , 0.]

Wf=assemble(W*dx())

dW=Wf-Wi
F1x=-dW/dl


#torno indietro e lo sposto lungo y
helpv=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[helpv] += [-dl , dl]

Wf=assemble(W*dx())

dW=Wf-Wi
F1y=-dW/dl

#torno indietro
helpv=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[helpv] += [0. , -dl]


#sposto lungo x il secondo filo
helpv=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[helpv] += [dl , 0.]

Wf=assemble(W*dx())
dW=Wf-Wi
F2x=-dW/dl


#torno indietro e lo sposto lungo y
helpv=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[helpv] += [-dl , dl]

Wf=assemble(W*dx())

dW=Wf-Wi
F2y=-dW/dl


#torno indietro
helpv=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[helpv] += [0., -dl]

i1=j1*pi*0.35*0.35
i2=j2*pi*0.35*0.35



#Forza totale (metodo di Maxwell)###################
T=outer(B,B)/mu-Identity(2)*inner(B,B)/mu/2


class Submesh1(SubDomain):
    def inside(self, x, on_boundary):
        return  pow(x[0],2)+pow(x[1]-2.5,2)<pow(0.35+0.05,2)
class Submesh2(SubDomain):
    def inside(self, x, on_boundary):
        return  pow(x[0],2)+pow(x[1]+2.5,2)<pow(0.35+0.05,2)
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
#plot(Dom1)
#plot(Dom2)
#interactive()
xv=Constant([1,0])
yv=Constant([0,1])
n1=FacetNormal(Dom1)
n2=FacetNormal(Dom2)
T1=T*n1
T2=T*n2
fmax1xa=assemble(T1[0]*ds1())
fmax1ya=assemble(T1[1]*ds1())
fmax2xa=assemble(T2[0]*ds2())
fmax2ya=assemble(T2[1]*ds2())


F1clx=assemble(-B[1]*j1*dx(1))
F2clx=assemble(-B[1]*j2*dx(2))
F1cly=assemble(B[0]*j1*dx(1))
F2cly=assemble(B[0]*j2*dx(2))
i1=j1*pi*0.35*0.35
i2=j2*pi*0.35*0.35
print('Maxwell')

print('F1x', fmax1xa)
print('F2x', fmax2xa)
print('F1y', fmax1ya)
print('F2y', fmax2ya)

print('PVW')

print("Fx1", F1x)
print("Fx2", F2x)
print("Fy1", F1y)
print("Fy2", F2y)

print('classic')

print('Fx1', F1clx)
print('Fx2', F2clx)
print('Fy1', F1cly)
print('Fy2', F2cly)

print('Teoric')

print('F', i1*i2*mu0/pi/2/5)
plot(B)
plot(As)
interactive()
