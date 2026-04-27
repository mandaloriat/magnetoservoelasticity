from dolfin import *



mesh = Mesh("Coil.xml")

mf3 = MeshFunction("size_t", mesh, 3, mesh.domains())
mf0 = MeshFunction("size_t", mesh, 0, mesh.domains())
mf2 = MeshFunction("size_t", mesh, "Coil_facet_region.xml")
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
ds = ds[mf2]
dx = dx[mf3]
#print(ds())
ds1 = Measure('dS')[mf2]
VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)

pippo = Expression("1.")
pippof = project(pippo, VL)
pippos = pippof *ds()
pippos1 = pippof *ds1()
a1 = assemble(pippos)
a2 = assemble(pippos1)
#print(ds())
#interactive()
#stop
VM = VN * VL
n = FacetNormal(mesh)
mu=1#4*pi*0.0000001
mu_inv=1/mu

plot(mf2)
Jn = Constant([0., 0., 1.])

v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) = split(u)
A = Function(VM)

lhs = (mu_inv*inner(rot(ua), rot(va)) +\
	inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
rhs = inner(avg(va), cross(n('+'), Jn))* ds1(1)

a = assemble(lhs)
b = assemble(rhs)
solve(a, A.vector(), b,"gmres", "ilu")



VL = VectorFunctionSpace(mesh, "Lagrange", 1)
#HL = Function(VL)
(As, p) = split(A)
B = rot(As)
AL = project(As, VL)
BL = project(B, VL)

Phi3 = inner(0.5*(B('-')+B('+')),n('+')) * ds1(3)
Phitot3 = assemble(Phi3)
print("Flusso sulla superficie 3 = ", Phitot3)
Phi4 = inner(B('-'),n('+')) * ds1(4)
Phitot4 = assemble(Phi4)
print("Flusso sulla superficie 4 = ", Phitot4)

plot(As,title="Potenziale magnetico vettoriale A")
plot(B,title="Campo magnetico B=rot(A)")
file = File('B.pvd')
file << BL

#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
#plot(HL,title="Campo magnetico B=rot(A) proiettato")
interactive()
