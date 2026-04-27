from dolfin import *
from functions import *
import numpy as np
import math
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.Get_rank()

#dolfin.set_log_active(True)
#dolfin.set_log_level(1)
parameters["form_compiler"]["optimize"] = True
parameters["form_compiler"]["cpp_optimize"] = True

#carico dati vari

with open('data/tempstrdata2.dat') as fid:
    indext=0
    for line in fid:
      for word in line.split():
        if indext == 0:
            mysolver = word
            indext+=1
        myprec = word

mesh = Mesh("geometry/mesh2.xml")
dim = mesh.topology().dim()
subdomains = MeshFunction("size_t", mesh, dim)
boundaries = MeshFunction("size_t", mesh, dim-1)
f = HDF5File(MPI.comm_world, 'data/subd2.h5', 'r')
f.read(subdomains,'subdomains')
f.read(boundaries,'boundaries')


print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())


dx = dx[subdomains]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VN = FunctionSpace(mesh, "N1curl", 1)
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
VVV = TensorFunctionSpace(mesh, "Lagrange", 1)

mu=Function(V0)
mr=Function(V1)
j=Function(V1)
f.read(mu,'mu')
f.read(mr,'mr')
f.read(j,'j')

#BCS########
  
def BC(x, on_boundary):
    return  on_boundary

#sistema
v = TestFunction(VN)
u = TrialFunction(VN)
A = Function(VN)
jamp=0.5 #la corrente in Ampere
epsilon=1e-8#parametro di regolarizzazione
jmax = 2e+7#massima corrente che passa nel coil (assumendo 1 A con fitting factor di 0.75 e 240 avvolgimenti
jval=jamp*jmax#la corrente che metto per simulare



#PETScOptions.set('pc_hypre_boomeramg_relax_type_coarse', 'jacobi')
#solver.parameters['absolute_tolerance'] = 0.0
#solver.parameters['relative_tolerance'] = 1.0e-10
#solver.parameters['maximum_iterations'] = 100
#solver.parameters['monitor_convergence'] = True


def solve_my_system(lhs, rhs, A, bcs):
    a = assemble(lhs)
    b = assemble(rhs)
    bcs.apply(a, b)
    if myprec == 'no':
        solve(a, A.vector(), b, mysolver)
    else:
        solve(a,A.vector(), b, mysolver, myprec)

lhs = (inner(rot(u), rot(v))/mu + epsilon*inner(u,v))*dx()
bcs = DirichletBC(VN, [0., 0., 0.], BC)
rhs = inner(rot(v),mr)*dx()
#rhs = rhs = inner(BoundaryRotor(v),mr)/BoundaryJacobian()* dx()
boundary_parts = MeshFunction("size_t", mesh, mesh.topology().dim()-1)

solve_my_system(lhs, rhs, A, bcs)


B=rot(A)

fid = File("results/B2.pvd")

fid << mixedproject(B,VV,mysolver,myprec)


with open('data/tempfloatdata2.dat') as fid:
    data = map(float, fid)
v_offset   = data[0]
alfa = data[2]*pi/180

f=cross(1e+7*j,B)
fmax1xa=-assemble(f[0]*dx(10))
fmax1ya=-assemble(f[1]*dx(10))
fmax1za=-assemble(f[2]*dx(10))

RP=[(2+2.1+1.95/2)*math.sin(alfa)*0.001,0.,(v_offset/2+2.1+(2.1+2+1.95/2)*math.cos(alfa))*0.001]#reference point for moment calculation
R=Function(VV)

Rcode = '''
#include <cmath>
namespace dolfin {
class Rclass : public Expression
{
public:

    std::shared_ptr<MeshFunction<std::size_t> > cell_data;
    double rpx,rpy,rpz;

    Rclass() : Expression(3) {}

void eval(Array<double>& values, const Array<double>& x, const ufc::cell& c) const {
    assert(cell_data);
    const Cell cell(*cell_data->mesh(), c.index);
    values[0] = x[0]-rpx;
    values[1] = x[1]-rpy;
    values[2] = x[2]-rpz;
    
  }
};
}
'''

RE = Expression(Rcode)
RE.cell_data = subdomains
RE.rpx = RP[0]
RE.rpy = RP[1]
RE.rpz = RP[2]
R.interpolate(RE)

cmax1xa=-assemble(cross(R,f)[0]*dx(10))
cmax1ya=-assemble(cross(R,f)[1]*dx(10))
cmax1za=-assemble(cross(R,f)[2]*dx(10))


N=240
Area=(7-2.2)*3.2*.75*1e-6
flux=assemble(inner(j,A)*dx(10))*N/Area

if rank == 0:
    with open('results/forces2.dat', 'a') as fid0:
        fid0.write("j = %.10f A\n" % jamp)
        fid0.write("epsilon = %.10f\n"  % epsilon)
        fid0.write("fx %.10f\n" % fmax1xa)
        fid0.write("fy %.10f\n" % fmax1ya)
        fid0.write("fz %.10f\n" % fmax1za)
        fid0.write("cx %.10f\n" % cmax1xa)
        fid0.write("cy %.10f\n" % cmax1ya)
        fid0.write("cz %.10f\n" % cmax1za)
        fid0.write("flux = %.10f\n" % flux)