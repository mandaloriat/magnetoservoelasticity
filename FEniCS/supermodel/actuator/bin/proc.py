from dolfin import *
from functions import *
import numpy as np
from math import sin, cos
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.Get_rank()

#dolfin.set_log_active(True)
#dolfin.set_log_level(1)
parameters["form_compiler"]["optimize"] = True
parameters["form_compiler"]["cpp_optimize"] = True

#carico dati vari

with open('data/tempstrdata.dat') as fid:
    indext=0
    for line in fid:
      for word in line.split():
        if indext == 0:
            mysolver = word
            indext+=1
        myprec = word

mesh = Mesh("geometry/mesh.xml")
dim = mesh.topology().dim()
subdomains = MeshFunction("size_t", mesh, dim)
boundaries = MeshFunction("size_t", mesh, dim-1)
f = HDF5File(MPI.comm_world, 'data/subd.h5', 'r')
f.read(subdomains,'subdomains')
f.read(boundaries,'boundaries')


print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())


dx = dx[subdomains]
#ds = Measure('dS')[subdomains]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VN = FunctionSpace(mesh, "N1curl", 1)
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
VVV = TensorFunctionSpace(mesh, "Lagrange", 1)
n= FacetNormal(mesh)
mu=Function(V0)
mr=Function(V1)
f.read(mu,'mu')
f.read(mr,'mr')

#BCS########
  
def BC(x, on_boundary):
    return  on_boundary

#sistema
v = TestFunction(VN)
u = TrialFunction(VN)
A = Function(VN)
epsilon=1e-8#parametro di regolarizzazione

if rank == 0:
    with open('results/forces.dat', 'a') as fid0:
      fid0.write("epsilon = %.10f\n"  % epsilon)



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
rhs =  (inner(rot(v),mr))*dx()
boundary_parts = MeshFunction("size_t", mesh, mesh.topology().dim()-1)

solve_my_system(lhs, rhs, A, bcs)


B=rot(A)

#fid = File("results/B.pvd")
#fid << mixedproject(B,VV)

T=outer(B,B)/mu-Identity(3)*inner(B,B)/mu/2
#f1=T*n
f2 = HDF5File(MPI.comm_world, 'data/Astemp.h5', 'w')
f2.write(mixedproject(T,VVV,mysolver,myprec),'T')

#fmax1xa=assemble(f1[0]('+')*(ds(3020)+ds(3021)))
#fmax1ya=assemble(f1[1]('+')*(ds(3020)+ds(3021)))
#fmax1za=assemble(f1[2]('+')*(ds(3020)+ds(3021)))



#RP=[(2+2.1+1.95/2)*math.sin(alfa)*0.001,0.,(v_offset/2+2.1+(2.1+2+1.95/2)*math.cos(alfa))*0.001]#reference point for moment calculation

#R=Function(VV)

#Rcode = '''
##include <cmath>
#namespace dolfin {
#class Rclass : public Expression
#{
#public:

    #std::shared_ptr<MeshFunction<std::size_t> > cell_data;
    #double rpx,rpy,rpz;

    #Rclass() : Expression(3) {}

#void eval(Array<double>& values, const Array<double>& x, const ufc::cell& c) const {
    #assert(cell_data);
    #const Cell cell(*cell_data->mesh(), c.index);
    #values[0] = x[0]-rpx;
    #values[1] = x[1]-rpy;
    #values[2] = x[2]-rpz;
    
  #}
#};
#}
#'''

#RE = Expression(Rcode)
#RE.cell_data = subdomains
#RE.rpx = RP[0]
#RE.rpy = RP[1]
#RE.rpz = RP[2]
#R.interpolate(RE)

#cmax1xa=assemble(cross(R,f1)[0]('+')*(ds(3020)+ds(3021)))
#cmax1ya=assemble(cross(R,f1)[1]('+')*(ds(3020)+ds(3021)))
#cmax1za=assemble(cross(R,f1)[2]('+')*(ds(3020)+ds(3021)))


#with open('results/forces.dat', 'a') as fid3:
    #fid3.write("Maxwell\n")
    #fid3.write("fx %.10f\n" % fmax1xa)
    #fid3.write("fy %.10f\n" % fmax1ya)
    #fid3.write("fz %.10f\n" % fmax1za)
    #fid3.write("cx %.10f\n" % cmax1xa)
    #fid3.write("cy %.10f\n" % cmax1ya)
    #fid3.write("cz %.10f\n" % cmax1za)