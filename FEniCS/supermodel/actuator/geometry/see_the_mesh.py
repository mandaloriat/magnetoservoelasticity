from dolfin import *
from IPython import embed	
import numpy as np
parameters["form_compiler"]["optimize"] = True
parameters["form_compiler"]["cpp_optimize"] = True

mesh = Mesh("mesh2.xml")
subdomains = MeshFunction("size_t", mesh, "mesh2_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh2_facet_region.xml")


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
Coil   = SubMesh(mesh, subdomains, 10)
Bias   = SubMesh(mesh, subdomains, 11)
Max1   = SubMesh(mesh, subdomains, 12)
Max2   = SubMesh(mesh, subdomains, 13)
Ext    = SubMesh(mesh, subdomains, 14)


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
plot(Coil)
plot(Bias)
#plot(Max1)
#plot(Max2)
#plot(Ext)
interactive()
