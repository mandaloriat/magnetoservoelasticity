import pickle

import numpy as np

from dolfin import *

#dolfin.set_log_active(True)

#dolfin.set_log_level(1)



#carico dati vari

with open('DATA/tempfloatdata.dat') as fid:

    data = map(float, fid)

offset=data[0]*0.001

ra=data[1]*0.001

rb=data[2]*0.001

#carico la mesh, i domini e creo gli spazi

mesh = Mesh("BIN/mesh.xml")

subdomains = MeshFunction("size_t", mesh, "BIN/mesh_physical_region.xml")

boundaries = MeshFunction("size_t", mesh, "BIN/mesh_facet_region.xml") 

dx = dx[subdomains]

V0 = FunctionSpace(mesh,'DG', 0)

V1 = VectorFunctionSpace(mesh, 'DG',0 )

VV = VectorFunctionSpace(mesh, "Lagrange", 2)

VVV = TensorFunctionSpace(mesh, "Lagrange", 1)

n = FacetNormal(mesh)



#carico i campi mu e mr

f = HDF5File(MPI.comm_world, 'BIN/subd.h5', 'r')

mu=Function(V0)

#mr=Function(V1)

f.read(mu,'mu')

#f.read(mr,'mr')



#carico la soluzione

#As = Function(VV)

B = Function(VV)

#BB = Function(VV)

#W= Function(V0)

T = Function(VVV)

f = HDF5File(MPI.comm_world, 'BIN/Astemp.h5', 'r')

#f.read(As,'As')

f.read(B,'B')

f.read(T,'T')

#f.read(BB,'BB')

#f.read(W,'W')

#fid = File("RESULTS/Bwithboundary%.4f.pvd" % offset)

#fid << B

#fid = File("RESULTS/Awithboundary%.4f.pvd" % offset)

#fid << As



# calcolo le forze



#(metodo di Maxwell)

#T=outer(B,B)/mu-Identity(3)*inner(B,B)/mu/2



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

dom1.array()[subdomains.array()==11] = 1

Dom1 = SubMesh(mesh, dom1, 1)

dom2 = CellFunction("size_t", mesh, 0)

dom2.array()[subdomains.array()==10] = 1

dom2.array()[subdomains.array()==12] = 1

Dom2=SubMesh(mesh, dom2, 1)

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



with open('RESULTS/FORCES.dat', 'a') as fid3:
    fid3.write("offset %.4f\n" %offset)
    fid3.write("ra %.6f\n" %ra)
    fid3.write("rb %.6f\n" %rb)
    fid3.write("Maxwell\n")
    fid3.write("fmax1xa %.10f\n" % fmax1xa)

    fid3.write("fmax2xa %.10f\n" % fmax2xa)

    fid3.write("fmax1ya %.10f\n" % fmax1ya)

    fid3.write("fmax2ya %.10f\n" % fmax2ya)

    fid3.write("fmax1za %.10f\n" % fmax1za)

    fid3.write("fmax2za %.10f\n" % fmax2za)

