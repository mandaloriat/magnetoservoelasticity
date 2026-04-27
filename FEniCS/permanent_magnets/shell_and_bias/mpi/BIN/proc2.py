from dolfin import *
import numpy as np
import pickle
from IPython import embed
from math import sin, cos
#dolfin.set_log_active(True)
#dolfin.set_log_level(1)

#carico dati vari
with open('DATA/tempfloatdata.dat') as fid:
    data = map(float, fid)
offset   = data[0]*0.001
ra       = data[1]*0.001
rb       = data[2]*0.001

with open('DATA/tempstrdata.dat') as fid:
    indext=0
    for line in fid:
      for word in line.split():
        if indext == 0:
            mysolver = word
            indext+=1
        myprec = word

mesh = Mesh("BIN/mesh.xml")
dim = mesh.topology().dim()
subdomains = MeshFunction("size_t", mesh, dim)
boundaries = MeshFunction("size_t", mesh, dim-1)
f = HDF5File(MPI.comm_world, 'BIN/subd.h5', 'r')
f.read(subdomains,'subdomains')
f.read(boundaries,'boundaries')
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dx = dx[subdomains]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "R", 0)
VV = VectorFunctionSpace(mesh, "Lagrange", 2)
VQ = VectorFunctionSpace(mesh, "Quadrature", 2, 7)
VVV = TensorFunctionSpace(mesh, "Lagrange", 1)
VM = VN 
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
BJME.ra = ra
BJME.rb = rb
BJME.order = 1.
BJME.domain_id = 20
BJM = Function(VQ)
BJM.interpolate(BJME)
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

mu=Function(V0)
mr=Function(V1)
f.read(mu,'mu')
f.read(mr,'mr')

#BCS########
  
def BC(x, on_boundary):
    return  on_boundary

#sistema
v = TestFunction(VM)
u = TrialFunction(VM)
#(va, vp) = split(v)
#(ua, up) =split(u)
A = Function(VM)


PETScOptions.set('pc_hypre_boomeramg_relax_type_coarse', 'jacobi')
#solver.parameters['absolute_tolerance'] = 0.0
#solver.parameters['relative_tolerance'] = 1.0e-10
#solver.parameters['maximum_iterations'] = 100
#solver.parameters['monitor_convergence'] = True

epsilon=1e-7
lhs = (inner(BoundaryRotor(u), BoundaryRotor(v)) /mu +epsilon*inner(u,v))/BoundaryJacobian() *dx()
#lhs = -2*inner(BoundaryGrad(u), BoundaryGrad(v)) /mu/BoundaryJacobian() *dx()
#bcs = DirichletBC(VM, [0., 0., 0.], BC)
a = assemble(lhs)
#rhs = rhs = inner(BoundaryRotor(va),mr)/BoundaryJacobian()* dx()
rhs = rhs = inner(BoundaryRotor(v),mr)/BoundaryJacobian()* dx()
b = assemble(rhs)
boundary_parts = MeshFunction("size_t", mesh, mesh.topology().dim()-1)
bcs = DirichletBC(VM, [0., 0., 0.], BC)
bcs.apply(a, b)

if myprec == 'no':
    solve(a, A.vector(), b, mysolver)
else:
    solve(a,A.vector(), b, mysolver, myprec)

As=A
B=BoundaryRotor(As)
T=outer(B,B)/mu-Identity(3)*inner(B,B)/mu/2
#BB=rot(As)
#Br=mu*mr
#h=B/mu-mr
#Br=mu*mr
#W=inner((B-Br),(B-Br))/2/mu/BoundaryJacobian()
#W=inner((h+mr),(h+mr))*mu/2/BoundaryJacobian()
f2 = HDF5File(MPI.comm_world, 'BIN/Astemp.h5', 'w')
#f2.write(project(As,VV),'As')
f2.write(project(B,VV),'B')
f2.write(project(T,VVV),'T')
#f2.write(project(BB,VV),'BB')
#f2.write(project(W,V0), 'W')

####PLV###

#ind=[ ]
#ind2=[ ]
#for cell in cells(mesh):
    #if subdomains[cell.index()]==1 or\
           #subdomains[cell.index()]==2 or\
           #subdomains[cell.index()]==3 or\
           #subdomains[cell.index()]==4 or\
           #subdomains[cell.index()]==5 or\
           #subdomains[cell.index()]==6 or\
           #subdomains[cell.index()]==7 or\
           #subdomains[cell.index()]==8 or\
           #subdomains[cell.index()]==9:
         #for vx in vertices(cell):
                            #ind.append(vx.index())
    #elif subdomains[cell.index()]==10:
         #for vx in vertices(cell):
                            #ind2.append(vx.index())
#shellarray = list(set(ind))     # togliere doppioni
#biasarray = list(set(ind2))     # togliere doppioni
#n_n = mesh.num_vertices()    # num nodi totali
#Vcg1 =  VectorFunctionSpace(mesh, "CG", 1)
#d2v = dof_to_vertex_map(Vcg1)
#aa= Function(Vcg1)
#vec_s = np.zeros(n_n*3)
##energia iniziale
#Wi=assemble(W*dx())
#dl=dl=MPI.min(MPI.comm_world, mesh.hmin())/20
##sposto lungo x lo shell-magnet
#dlv=[dl, 0., 0.]
#if len(shellarray) > 0:
    #vec_s[np.multiply(3,shellarray)] = dlv[0]
    #vec_s[np.multiply(3,shellarray)+1] = dlv[1]
    #vec_s[np.multiply(3,shellarray)+2] = dlv[2]
#aa.vector().set_local(vec_s[d2v])
#aa.vector().apply('')
#mesh.move(aa)
#Wf=assemble(W*dx())
#dW=Wf-Wi
#F1x=-dW/dl

##torno indietro e lo sposto lungo y
#dlv=[-dl, dl, 0.]
#if len(shellarray) > 0:
    #vec_s[np.multiply(3,shellarray)] = dlv[0]
    #vec_s[np.multiply(3,shellarray)+1] = dlv[1]
    #vec_s[np.multiply(3,shellarray)+2] = dlv[2]
#aa.vector().set_local(vec_s[d2v])
#aa.vector().apply('')
#mesh.move(aa)
#Wf=assemble(W*dx())
#dW=Wf-Wi
#F1y=-dW/dl

##torno indietro e lo sposto lungo z
#dlv=[0., -dl, dl]
#if len(shellarray) > 0:
    #vec_s[np.multiply(3,shellarray)] = dlv[0]
    #vec_s[np.multiply(3,shellarray)+1] = dlv[1]
    #vec_s[np.multiply(3,shellarray)+2] = dlv[2]
#aa.vector().set_local(vec_s[d2v])
#aa.vector().apply('')
#mesh.move(aa)
#Wf=assemble(W*dx())
#dW=Wf-Wi
#F1z=-dW/dl

##torno indietro
#dlv=[0., 0., -dl]
#if len(shellarray) > 0:
    #vec_s[np.multiply(3,shellarray)] = dlv[0]
    #vec_s[np.multiply(3,shellarray)+1] = dlv[1]
    #vec_s[np.multiply(3,shellarray)+2] = dlv[2]
#aa.vector().set_local(vec_s[d2v])
#aa.vector().apply('')
#mesh.move(aa)

#vec_s = np.zeros(n_n*3)
#aa= Function(Vcg1)

##sposto lungo x il bias-magnet
#dlv=[dl, 0., 0.]
#if len(biasarray) > 0:
    #vec_s[np.multiply(3,biasarray)] = dlv[0]
    #vec_s[np.multiply(3,biasarray)+1] = dlv[1]
    #vec_s[np.multiply(3,biasarray)+2] = dlv[2]
#aa.vector().set_local(vec_s[d2v])
#aa.vector().set_local(vec_s[d2v])
#aa.vector().apply('')
#mesh.move(aa)
#Wf=assemble(W*dx())
#dW=Wf-Wi
#F2x=-dW/dl

##torno indietro e lo sposto lungo y
#dlv=[-dl, dl, 0.]
#if len(biasarray) > 0:
    #vec_s[np.multiply(3,biasarray)] = dlv[0]
    #vec_s[np.multiply(3,biasarray)+1] = dlv[1]
    #vec_s[np.multiply(3,biasarray)+2] = dlv[2]
#aa.vector().set_local(vec_s[d2v])
#aa.vector().apply('')
#mesh.move(aa)
#Wf=assemble(W*dx())
#dW=Wf-Wi
#F2y=-dW/dl

##torno indietro e lo sposto lungo z
#dlv=[0., -dl, dl]
#if len(biasarray) > 0:
    #vec_s[np.multiply(3,biasarray)] = dlv[0]
    #vec_s[np.multiply(3,biasarray)+1] = dlv[1]
    #vec_s[np.multiply(3,biasarray)+2] = dlv[2]
#aa.vector().set_local(vec_s[d2v])
#aa.vector().apply('')
#mesh.move(aa)
#Wf=assemble(W*dx())
#dW=Wf-Wi
#F2z=-dW/dl

##torno indietro
#dlv=[0., 0., -dl]
#if len(biasarray) > 0:
    #vec_s[np.multiply(3,biasarray)] = dlv[0]
    #vec_s[np.multiply(3,biasarray)+1] = dlv[1]
    #vec_s[np.multiply(3,biasarray)+2] = dlv[2]
#aa.vector().set_local(vec_s[d2v])
#aa.vector().apply('')
#mesh.move(aa)



####MAXWELL###
#T=outer(B,B)/mu-Identity(3)*inner(B,B)/mu/2
#markers = CellFunction("size_t", mesh)
#f.read(markers,'markers')
#dsmax = Measure("ds", markers)
#plot(markers)
#interactive()
#fmax1xa=assemble(T[0]*n*dsmax(1))
#fmax1ya=assemble(T[1]*n*dsmax(1))
#fmax1za=assemble(T[2]*n*dsmax(1))
#fmax2xa=assemble(T[0]*n*dsmax(2))
#fmax2ya=assemble(T[1]*n*dsmax(2))
#fmax2za=assemble(T[2]*n*dsmax(2))


#with open('RESULTS/FORCES.dat', 'a') as fid3:
    #fid3.write("offset %.4f\n" %offset)
    #fid3.write("dl %.10f\n" %dl)
    #fid3.write("ra %.6f\n" %ra)
    #fid3.write("rb %.6f\n" %rb)
    #fid3.write("PVW\n")
    #fid3.write("F1x %.10f\n" % F1x)
    #fid3.write("F2x %.10f\n" % F2x)
    #fid3.write("F1y %.10f\n" % F1y)
    #fid3.write("F2y %.10f\n" % F2y)
    #fid3.write("F1z %.10f\n" % F1z)
    #fid3.write("F2z %.10f\n" % F2z)
    #fid3.write("fmax1xa %.10f\n" % fmax1xa)
    #fid3.write("fmax2xa %.10f\n" % fmax2xa)
    #fid3.write("fmax1ya %.10f\n" % fmax1ya)
    #fid3.write("fmax2ya %.10f\n" % fmax2ya)
    #fid3.write("fmax1za %.10f\n" % fmax1za)
    #fid3.write("fmax2za %.10f\n" % fmax2za)
