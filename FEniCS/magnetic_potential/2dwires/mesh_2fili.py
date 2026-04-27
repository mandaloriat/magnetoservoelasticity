import dolfin
from mshr import *

domain = Rectangle(dolfin.Point(-200., -200.), dolfin.Point(200., 200.))
domain.set_subdomain(3, Circle(dolfin.Point(0., -2.5), 3*0.35))
domain.set_subdomain(4, Circle(dolfin.Point(0.,  2.5), 3*0.35))
domain.set_subdomain(1, Circle(dolfin.Point(0., -2.5), 0.35))
domain.set_subdomain(2, Circle(dolfin.Point(0.,  2.5), 0.35))

mesh2d = generate_mesh(domain, 45)
print(mesh2d)
dolfin.plot(mesh2d, "2D mesh")

# Convert subdomains to mesh function for plotting
mf = dolfin.MeshFunction("size_t", mesh2d, 2, mesh2d.domains())
dolfin.plot(mf, "Subdomains")

dolfin.interactive()

pippomesh = dolfin.File("mesh.xml")
pippomesh << mesh2d

pippodomains = dolfin.File("mesh_domains.xml")
pippodomains << mf
