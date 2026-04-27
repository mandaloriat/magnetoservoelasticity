from dolfin import *
import numpy as np
from IPython import embed	


mesh = Mesh("BIN/mesh.xml")
subdomains = MeshFunction("size_t", mesh, "BIN/mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "BIN/mesh_facet_region.xml")

V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )


#costruisco il campo di mu
mu=Function(V0)
mu0=4*pi*1e-7#permeabilita' nel vuoto
mu1=1.05*mu0
mu_val=[0, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu0, mu0, mu0, mu0]
#mu_val=[0, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu1, mu0, mu0, mu0]#no bias magnet
helpv = np.asarray(subdomains.array(), dtype=np.int32)
mu.vector()[:] = np.choose(helpv, mu_val)


##costruisco il campo di magnetizzazione permanente
br=1.43
br2=1.17
mrt=br/mu1
mrt2=br2/mu1
cos225=cos(22.5*pi/180)*mrt
sin225=sin(22.5*pi/180)*mrt

mr0 = np.array([0, 0, -cos225, -cos225, -sin225, sin225, cos225, cos225,
sin225, -sin225, 0, 0, 0, 0, 0])
mr1 = np.array([0, 0, sin225, -sin225, -cos225, -cos225, -sin225,
sin225, cos225, cos225, 0, 0, 0, 0, 0])
mr2 = np.array([0, mrt, 0, 0, 0, 0, 0, 0, 0, 0, mrt2, 0, 0, 0, 0])
mrx = np.array([mr0, mr1, mr2])
mr=Function(V1)

MRcode = '''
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

f = HDF5File(MPI.comm_world, 'BIN/subd.h5', 'w')
f.write(subdomains,'subdomains')
f.write(boundaries,'boundaries')
f.write(mu,'mu')
f.write(mr,'mr')

#definisco i domini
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
Max1   = SubMesh(mesh, subdomains, 11)
Max2   = SubMesh(mesh, subdomains, 12)
Ext    = SubMesh(mesh, subdomains, 13)
Bndry  = SubMesh(mesh, subdomains, 14)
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
plot(Shell)
plot(Bias)
plot(Max1)
plot(Max2)
plot(Ext)
plot(Bndry)
interactive()
