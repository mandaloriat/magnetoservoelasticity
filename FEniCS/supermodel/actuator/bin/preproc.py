from dolfin import *
import numpy as np
from IPython import embed	

parameters["form_compiler"]["optimize"] = True
parameters["form_compiler"]["cpp_optimize"] = True

mesh = Mesh("geometry/mesh.xml")
subdomains = MeshFunction("size_t", mesh, "geometry/mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "geometry/mesh_facet_region.xml")

V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )

#costruisco il campo di mu
mu=Function(V0)
mu0=4*pi*1e-7#permeabilita' nel vuoto
mu1=1.05*mu0
mu_val=[0, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu0, mu1, mu0, mu0, mu0]
helpv = np.asarray(subdomains.array(), dtype=np.int32)
mu.vector()[:] = np.choose(helpv, mu_val)


##costruisco il campo di magnetizzazione permanente
br=1.43
br2=1.17
mrt=br/mu0
mrt2=br2/mu0
cos225=cos(22.5*pi/180)*mrt
sin225=sin(22.5*pi/180)*mrt

mr0 = np.array([0,  0, cos225, sin225, -sin225, -cos225, -cos225, -sin225,  sin225,  cos225, 0,    0, 0, 0, 0])
mr1 = np.array([0,  0, sin225, cos225,  cos225,  sin225, -sin225, -cos225, -cos225, -sin225, 0,    0, 0, 0, 0])
mr2 = np.array([0, mrt,     0,       0,      0,       0,       0,       0,        0,      0, 0, mrt2, 0, 0, 0])
mrx = np.array([mr0, mr1, mr2])
mr=Function(V1)

MRcode = '''
#include <iostream>
class MRclass : public Expression
{
public:

     std::shared_ptr<MeshFunction<std::size_t> > cell_data;
     PyObject * mrx;

     MRclass() : Expression(3) {}

     void eval(Array<double>& values, const Array<double>& x, const
ufc::cell& c) const {
         assert(cell_data);
         const Cell cell(*cell_data->mesh(), c.index);
         int domain_id = (*cell_data)[cell.index()];
        long int idx[2];
        idx[1] = domain_id;
        for (int i=0; i < 3; i++) {
            idx[0] = i;
             values[i] = *(double*)PyArray_GetPtr((PyArrayObject*)mrx, idx);
        }
     }
};
'''

MRE = Expression(MRcode)
MRE.cell_data = subdomains
MRE.mrx = mrx
mr.interpolate(MRE)
#pippo = File("geometry/mr.pvd")
#pippo << mr
#pippo = File("geometry/mu.pvd")
#pippo << mu
#pippo = File("geometry/j.pvd")
#pippo << j

#salvo i campi
f = HDF5File(MPI.comm_world, 'data/subd.h5', 'w')
f.write(subdomains,'subdomains')
f.write(boundaries,'boundaries')
f.write(mu,'mu')
f.write(mr,'mr')
