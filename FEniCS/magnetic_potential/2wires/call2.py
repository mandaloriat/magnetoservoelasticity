from dolfin import *
import numpy
from IPython import embed
dolfin.set_log_active(True)
dolfin.set_log_level(1)

mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
Int1 = SubMesh(mesh, subdomains,  1)
Int2 = SubMesh(mesh, subdomains,  2)
Mid1 = SubMesh(mesh, subdomains,  3)
Mid2 = SubMesh(mesh, subdomains,  4)
Ext  = SubMesh(mesh, subdomains,  5)
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
VM = VN * VL
n = FacetNormal(mesh)

#costruisco il campo di mu
mu=Function(V0)
mu0=4*pi*1e-7#permeabilita' nel vuoto
mu_val=[mu0,mu0,mu0,mu0, mu0, mu0]
help = numpy.asarray(subdomains.array(), dtype=numpy.int32)
mu.vector()[:] = numpy.choose(help, mu_val)
#costruisco il campo di magnetizzazione permanente (in questo esercizio e' nullo)
mr_0=[0,0, 0, 0, 0, 0]
mr_1=[0, 0, 0, 0, 0, 0]
mr_2=[0, 0, 0, 0, 0, 0]
mr=Function(V1)
mr.vector()[0:len(mr.vector())-2:3] = numpy.choose(help, mr_0)
mr.vector()[1:len(mr.vector())-1:3] = numpy.choose(help, mr_1)
mr.vector()[2:len(mr.vector()):3] = numpy.choose(help, mr_2)

#boundary conditions
u0 = Constant([0.,0.,0.])
def u0_boundary(x, on_boundary):
    return on_boundary
bc = DirichletBC(VN, u0, u0_boundary)

#sistema
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)
j1=1e6
j2=j1
J1=Constant([0,0,j1])
J2=Constant([0,0,j2])
Js1=J1*0.35/2
Js2=J2*0.35/2
Vtem=FunctionSpace(mesh,"R",0)
tem=Function(Vtem)
tem.vector()[:] = 1
vol1 = assemble(tem*dx(1)) 
vol2 = assemble(tem*dx(2)) 
print("v1", vol1)
print("v2", vol2)
exit()
lhs = (inner(rot(ua), rot(va))/mu    +\
  inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
#a = assemble(lhs)
rhs = inner(avg(va),Js1)*(dsi(5)+dsi(6)) + inner(avg(va),Js2)*(dsi(7)+dsi(8))
#b = assemble(rhs)
solve(lhs==rhs, A, bcs = bc)
(As, p) = split(A)
B = rot(As)
BL=project(B,VV)
fid = File("Bs.pvd")
fid << BL
h=B/mu-mr
Br=mu*mr


xv=Constant([1,0,0])
yv=Constant([0,1,0])
zv=Constant([0,0,1])

#Forza totale (metodo di Maxwell)
T=outer(B,B)/mu-Identity(3)*inner(B,B)/mu/2
T2=T*n
fmax1xa=assemble(inner(xv,T2)*(dse(9)+dse(10)+dse(13)+dse(14)))+assemble(inner(xv,T2('+'))*(dsi(1)+dsi(2)))
fmax1ya=assemble(inner(yv,T2)*(dse(9)+dse(10)+dse(13)+dse(14)))+assemble(inner(yv,T2('+'))*(dsi(1)+dsi(2)))
fmax1za=assemble(inner(zv,T2)*(dse(9)+dse(10)+dse(13)+dse(14)))+assemble(inner(zv,T2('+'))*(dsi(1)+dsi(2)))
fmax2xa=assemble(inner(xv,T2)*(dse(11)+dse(12)+dse(15)+dse(16)))+assemble(inner(xv,T2('+'))*(dsi(3)+dsi(4)))
fmax2ya=assemble(inner(yv,T2)*(dse(11)+dse(12)+dse(15)+dse(16)))+assemble(inner(yv,T2('+'))*(dsi(3)+dsi(4)))
fmax2za=assemble(inner(zv,T2)*(dse(11)+dse(12)+dse(15)+dse(16)))+assemble(inner(zv,T2('+'))*(dsi(3)+dsi(4)))





#Forza totale (metodo PLV)
W=inner((B-Br),(B-Br))/2/mu
Wc=inner((h+mr),(h+mr))*mu/2

#energia iniziale
Wi=assemble(W*dx())#primo passo per la sfera a
Wci=assemble(Wc*dx())#primo passo per la sfera a

ds=1e-7

#sposto lungo x il primo filo
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [ds , 0. , 0.]

Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F1x=-dW/ds
F1xc=-dWc/ds


#torno indietro e lo sposto lungo y
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [-ds , ds , 0.]

Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F1y=-dW/ds
F1yc=-dWc/ds


#torno indietro e lo sposto lungo z
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , -ds , ds]

Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F1z=-dW/ds
F1zc=-dWc/ds

#torno indietro
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , 0. , -ds]


#sposto lungo x il secondo filo
help=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [ds , 0. , 0.]

Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F2x=-dW/ds
F2xc=-dWc/ds


#torno indietro e lo sposto lungo y
help=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [-ds , ds , 0.]

Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F2y=-dW/ds
F2yc=-dWc/ds


#torno indietro e lo sposto lungo z
help=Int2.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , -ds , ds]

Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F2z=-dW/ds
F2zc=-dWc/ds

#torno indietro
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , 0. , -ds]


F1clx=assemble(inner(xv,cross(J1,B))*dx(1))
F2clx=assemble(inner(xv,cross(J2,B))*dx(2))
F1cly=assemble(inner(yv,cross(J1,B))*dx(1))
F2cly=assemble(inner(yv,cross(J2,B))*dx(2))
F1clz=assemble(inner(zv,cross(J1,B))*dx(1))
F2clz=assemble(inner(zv,cross(J2,B))*dx(2))
i1=j1*pi*0.35*0.35
i2=j2*pi*0.35*0.35

print('Maxwell')

print('F1x', fmax1xa)
print('F2x', fmax2xa)
print('F1z', fmax1ya)
print('F2z', fmax2ya)
print('F1z', fmax1za)
print('F2z', fmax2za)

print('PVW')

print("Fx1", F1x)
print("Fx2", F2x)
print("Fy1", F1y)
print("Fy2", F2y)
print("Fz1", F1z)
print("Fz2", F2z)

print('classic')

print('Fx1', F1clx)
print('Fx2', F2clx)
print('Fy1', F1cly)
print('Fy2', F2cly)
print('Fz1', F1clz)
print('Fz2', F2clz)

print('Teoric')

print('Fx', i1*i2*mu0/pi)
