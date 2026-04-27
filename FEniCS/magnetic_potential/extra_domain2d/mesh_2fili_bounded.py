import dolfin
from mshr import *
d1=10
d2=20
r=0.35
D=5
domain = Rectangle(dolfin.Point(-d2, -d2), dolfin.Point(d2, d2))
domain.set_subdomain(7, Circle(dolfin.Point(0., D/2), 3*r))
domain.set_subdomain(8, Circle(dolfin.Point(0., -D/2), 3*r))
domain.set_subdomain(1, Circle(dolfin.Point(0., D/2), r))
domain.set_subdomain(2, Circle(dolfin.Point(0., -D/2), r))
domain.set_subdomain(3, Polygon([dolfin.Point(d2,d2),dolfin.Point(-d2,d2),dolfin.Point(-d1,d1),dolfin.Point(d1,d1)]))
domain.set_subdomain(4, Polygon([dolfin.Point(d2,-d2),dolfin.Point(d2,d2),dolfin.Point(d1,d1),dolfin.Point(d1,-d1)]))
domain.set_subdomain(5, Polygon([dolfin.Point(-d2,-d2),dolfin.Point(d2,-d2),dolfin.Point(d1,-d1),dolfin.Point(-d1,-d1)]))
domain.set_subdomain(6, Polygon([dolfin.Point(-d2,d2),dolfin.Point(-d2,-d2),dolfin.Point(-d1,-d1),dolfin.Point(-d1,d1)]))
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
