import dolfin
from mshr import *
from math import sqrt
d1=4
d2=10
d3=15
r=0.35
D=2.5
domain = Circle(dolfin.Point(0., 0.), d3)
domain.set_subdomain(3, Circle(dolfin.Point(0., 0.), d2))
domain.set_subdomain(4, Rectangle(dolfin.Point(-d1, -d1), dolfin.Point(d1, d1)))
domain.set_subdomain(5, Circle(dolfin.Point(0., D), 3*r))
domain.set_subdomain(6, Circle(dolfin.Point(0., -D), 3*r))
domain.set_subdomain(1, Circle(dolfin.Point(0., D), r))
domain.set_subdomain(2, Circle(dolfin.Point(0., -D), r))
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
