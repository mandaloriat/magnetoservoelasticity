import pickle
import numpy as np
from functions import *
from dolfin import *
import math
#dolfin.set_log_active(True)
#dolfin.set_log_level(1)
parameters["form_compiler"]["optimize"] = True
parameters["form_compiler"]["cpp_optimize"] = True
parameters["allow_extrapolation"] = True



with open('data/tempfloatdata.dat') as fid:
	data = map(float, fid)
v_offset   = data[0]
alfa = data[2]*pi/180

#carico la mesh, i domini e creo gli spazi
mesh = Mesh("geometry/mesh.xml")
subdomains = MeshFunction("size_t", mesh, "geometry/mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "geometry/mesh_facet_region.xml")
dx = dx[subdomains]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VVV = TensorFunctionSpace(mesh, "Lagrange", 1)
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
n = FacetNormal(mesh)

#carico il campo mu
f = HDF5File(MPI.comm_world, 'data/subd.h5', 'r')
mu=Function(V0)
f.read(mu,'mu')

#carico la soluzione
T = Function(VVV)
f = HDF5File(MPI.comm_world, 'data/Astemp.h5', 'r')
f.read(T,'T')

#Maxwell Domains

dom1 = CellFunction("size_t", mesh, 0)
dom1.array()[subdomains.array()==1] = 1
dom1.array()[subdomains.array()==2] = 1
dom1.array()[subdomains.array()==3] = 1
dom1.array()[subdomains.array()==4] = 1
dom1.array()[subdomains.array()==5] = 1
dom1.array()[subdomains.array()==6] = 1
dom1.array()[subdomains.array()==7] = 1
dom1.array()[subdomains.array()==8] = 1
dom1.array()[subdomains.array()==9] = 1
dom1.array()[subdomains.array()==12] = 1
Dom1 = SubMesh(mesh, dom1, 1)
#dom2 = CellFunction("size_t", mesh, 0)
#dom2.array()[subdomains.array()==10] = 1
#dom2.array()[subdomains.array()==11] = 1
#dom2.array()[subdomains.array()==13] = 1
#Dom2=SubMesh(mesh, dom2, 1)

ds1 = Measure("ds", domain=Dom1)
#ds2 = Measure("ds", domain=Dom2)
n1=FacetNormal(Dom1)
#n2=FacetNormal(Dom2)
f1=T*n1
#f2=T*n2
fmax1xa=assemble(f1[0]*ds1())
fmax1ya=assemble(f1[1]*ds1())
fmax1za=assemble(f1[2]*ds1())
#fmax2xa=assemble(f2[0]*ds2())
#fmax2ya=assemble(f2[1]*ds2())
#fmax2za=assemble(f2[2]*ds2())

#Maxwell Moment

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

cmax1xa=assemble(cross(R,f1)[0]*ds1())
cmax1ya=assemble(cross(R,f1)[1]*ds1())
cmax1za=assemble(cross(R,f1)[2]*ds1())
#cmax2xa=assemble(cross(R,f2)[0]*ds2())
#cmax2ya=assemble(cross(R,f2)[1]*ds2())
#cmax2za=assemble(cross(R,f2)[2]*ds2())


with open('results/forces.dat', 'a') as fid3:
	fid3.write("Maxwell\n")
	fid3.write("fx %.10f\n" % fmax1xa)
	fid3.write("fy %.10f\n" % fmax1ya)
	fid3.write("fz %.10f\n" % fmax1za)
	fid3.write("cx %.10f\n" % cmax1xa)
	fid3.write("cy %.10f\n" % cmax1ya)
	fid3.write("cz %.10f\n" % cmax1za)
