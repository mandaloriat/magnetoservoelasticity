from dolfin import *
import numpy
from IPython import embed
dolfin.set_log_active(True)
dolfin.set_log_level(1)

mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
nodes = MeshFunction("size_t", mesh, 0)
nodes.set_all(0)
Int1 = SubMesh(mesh, subdomains,  1)
Int2 = SubMesh(mesh, subdomains,  2)
Mid1 = SubMesh(mesh, subdomains,  3)
Mid2 = SubMesh(mesh, subdomains,  4)
V0 = FunctionSpace(mesh,'DG', 0)
pip=Function(V0)

dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]

n = FacetNormal(mesh)
a1=assemble((pip+Constant(1))*dx(1))


help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [3, 0.,0.]

Mid1.move(Int1)
Mid1.smooth()
a2=assemble((pip+Constant(1))*dx(1))
print(a1)
print(a2)
plot(SubMesh(mesh, subdomains,  1))
plot(SubMesh(mesh, subdomains,  3))
interactive()




