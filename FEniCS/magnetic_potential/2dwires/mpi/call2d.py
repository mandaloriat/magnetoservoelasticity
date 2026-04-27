from dolfin import *
import numpy as np
from IPython import embed
dolfin.set_log_active(True)
dolfin.set_log_level(1)
mesh = Mesh("mesh.xml")
dim = mesh.topology().dim()
#subdomains = MeshFunction("size_t", mesh, "mesh_domains.xml")
subdomains = MeshFunction("size_t", mesh, dim, mesh.domains())
f = HDF5File(MPI.comm_world, 'BIN/subd.h5', 'r')
#Int1 = SubMesh(mesh, subdomains,  1)
#Int2 = SubMesh(mesh, subdomains,  2)
#Ext  = SubMesh(mesh, subdomains,  0)
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
dx = dx[subdomains]
V0 = FunctionSpace(mesh,'DG', 0)
V1 = VectorFunctionSpace(mesh, 'DG',0 )
VL = FunctionSpace(mesh, "Lagrange", 2)
VR = FunctionSpace(mesh, "R", 0)
VM = VL * VR
VV = VectorFunctionSpace(mesh, "Lagrange", 1)
n = FacetNormal(mesh)
#costruisco il campo di mu
mu=Function(V0)
mu0=4*pi*1e-7#permeabilita' nel vuoto
#mu_val=[mu0,mu0,mu0,mu0,mu0]
#helpv = numpy.asarray(subdomains.array(), dtype=numpy.int32)if len(helpv)>0:
#mu.vector()[:] = numpy.choose(helpv, mu_val)
##costruisco il campo di magnetizzazione permanente (in questo esercizio e' nullo)
#mr_0=[0, 0, 0, 0, 0]
#mr_1=[0, 0, 0, 0, 0]
mr=Function(V1)

#mr.vector()[0:len(mr.vector())-1:2] = numpy.choose(helpv, mr_0)
#mr.vector()[1:len(mr.vector()):2] = numpy.choose(helpv, mr_1)
#f.write(mu, 'mu')
#f.write(mr, 'mr')
f.read(mu,'mu')
f.read(mr,'mr')
f.read(subdomains, 'subdomains')
#sistema
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)
j1=1000000
j2=j1

lhs = (inner(rot(ua), rot(va)))/mu*dx()+vp*ua*dx()+va*up*dx()
a = assemble(lhs)
rhs = va*j1*dx(1) + va*j2*dx(2)
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B,VV)
fid = File("B2d.pvd")
fid << BL
h=B/mu-mr
Br=mu*mr

#exit()

#Forza totale (metodo PLV)
ind=[ ]
ind2=[ ]
for cell in cells(mesh):
	if subdomains[cell.index()]==1:
	     for vx in vertices(cell):
                            ind.append(vx.index())
	elif subdomains[cell.index()]==2:
	     for vx in vertices(cell):
                            ind2.append(vx.index())
array1 = list(set(ind))     # togliere doppioni
array2 = list(set(ind2))     # togliere doppioni

n_n = mesh.num_vertices()    # num nodi totali
Vcg1 =  VectorFunctionSpace(mesh, "CG", 1)
d2v = dof_to_vertex_map(Vcg1)
aa= Function(Vcg1)
vec_s = np.zeros(n_n*3)


W=inner((B-Br),(B-Br))/2/mu
Wc=inner((h+mr),(h+mr))*mu/2

#energia iniziale

Wi=assemble(W*dx())#primo passo per la sfera a
Wci=assemble(Wc*dx())#primo passo per la sfera a

dl=1e-5

#sposto lungo x il primo filo
dlv=[dl, 0.]
if len(array1) > 0:
	vec_s[np.multiply(2,array1)] = dlv[0]
	vec_s[np.multiply(2,array1)+1] = dlv[1]
	aa.vector().set_local(vec_s[d2v])
aa.vector().apply('')
mesh.move(aa)
plot(aa)
Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F1x=-dW/dl
F1xc=-dWc/dl


#torno indietro e lo sposto lungo y
dlv=[-dl, dl]
if len(array1) > 0:
	vec_s[np.multiply(2,array1)] = dlv[0]
	vec_s[np.multiply(2,array1)+1] = dlv[1]
	aa.vector().set_local(vec_s[d2v])
aa.vector().apply('')
mesh.move(aa)
plot(aa)
Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F1y=-dW/dl
F1yc=-dWc/dl

#torno indietro
dlv=[0., -dl]
if len(array1) > 0:
	vec_s[np.multiply(2,array1)] = dlv[0]
	vec_s[np.multiply(2,array1)+1] = dlv[1]
	aa.vector().set_local(vec_s[d2v])
aa.vector().apply('')
mesh.move(aa)
plot(aa)


vec_s = np.zeros(n_n*3)
aa= Function(Vcg1)


#sposto lungo x il secondo filo
dlv=[dl, 0.]
if len(array2) > 0:
	vec_s[np.multiply(2,array2)] = dlv[0]
	vec_s[np.multiply(2,array2)+1] = dlv[1]
	aa.vector().set_local(vec_s[d2v])
aa.vector().apply('')
mesh.move(aa)
plot(aa)
Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F2x=-dW/dl
F2xc=-dWc/dl


#torno indietro e lo sposto lungo y
dlv=[-dl, dl]
if len(array2) > 0:
	vec_s[np.multiply(2,array2)] = dlv[0]
	vec_s[np.multiply(2,array2)+1] = dlv[1]
	aa.vector().set_local(vec_s[d2v])
aa.vector().apply('')
mesh.move(aa)
plot(aa)
interactive()
Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a

dW=Wf-Wi
dWc=Wcf-Wci
F2y=-dW/dl
F2yc=-dWc/dl


#torno indietro
dlv=[0., -dl]
if len(array2) > 0:
	vec_s[np.multiply(2,array2)] = dlv[0]
	vec_s[np.multiply(2,array2)+1] = dlv[1]
	aa.vector().set_local(vec_s[d2v])
aa.vector().apply('')
mesh.move(aa)

i1=j1*pi*0.35*0.35
i2=j2*pi*0.35*0.35



##Forza totale (metodo di Maxwell)###################
#T=outer(B,B)/mu-Identity(2)*inner(B,B)/mu/2


#class Submesh1(SubDomain):
    #def inside(self, x, on_boundary):
        #return  x[0]*x[0]+(x[1]-2.5)*(x[1]-2.5)<40*0.35*0.35
#class Submesh2(SubDomain):
    #def inside(self, x, on_boundary):
        #return  x[0]*x[0]+(x[1]+2.5)*(x[1]+2.5)<40*0.35*0.35

#submesh1=Submesh1()
#submesh2=Submesh2()
#markers1 = CellFunction("size_t", mesh)
#markers2 = CellFunction("size_t", mesh)
#markers1.set_all(0)
#markers2.set_all(0)
#submesh1.mark(markers1, 1)
#submesh2.mark(markers2, 2)
#Dom1 = SubMesh(mesh, markers1,  1)
#Dom1_2 = SubMesh(mesh, markers1,  0)
#Dom2 = SubMesh(mesh, markers2,  2)
#Dom2_2 = SubMesh(mesh, markers2,  0)
#ds1 = Measure("ds", domain=Dom1)
#ds2 = Measure("ds", domain=Dom2)
#ds1_2 = Measure("ds", domain=Dom1_2)
#ds2_2 = Measure("ds", domain=Dom2_2)
#plot(Dom1)
#plot(Dom2)
#plot(Dom1_2)
#plot(Dom2_2)
#interactive()
#xv=Constant([1,0])
#yv=Constant([0,1])
#n1=FacetNormal(Dom1)
#n2=FacetNormal(Dom2)
#n1_2=FacetNormal(Dom1_2)
#n2_2=FacetNormal(Dom2_2)
#T1=T*n1
#T2=T*n2
#T1_2=T*n1_2
#T2_2=T*n2_2
#T0=T*n
#fmax1xa=(assemble(T1[0]*ds1())-assemble(T1_2[0]*ds1_2())+assemble(T0[0]*ds()))/2
#fmax1ya=(assemble(T1[1]*ds1())-assemble(T1_2[1]*ds1_2())+assemble(T0[1]*ds()))/2
#fmax2xa=(assemble(T2[0]*ds2())-assemble(T2_2[0]*ds2_2())+assemble(T0[0]*ds()))/2
#fmax2ya=(assemble(T2[1]*ds2())-assemble(T2_2[1]*ds2_2())+assemble(T0[1]*ds()))/2


F1clx=assemble(-B[1]*j1*dx(1))
F2clx=assemble(-B[1]*j2*dx(2))
F1cly=assemble(B[0]*j1*dx(1))
F2cly=assemble(B[0]*j2*dx(2))
i1=j1*pi*0.35*0.35
i2=j2*pi*0.35*0.35
#print('Maxwell')

#print('F1x', fmax1xa)
#print('F2x', fmax2xa)
#print('F1y', fmax1ya)
#print('F2y', fmax2ya)

print('PVW')

print("Fx1", F1x)
print("Fx2", F2x)
print("Fy1", F1y)
print("Fy2", F2y)

print('classic')

print('Fx1', F1clx)
print('Fx2', F2clx)
print('Fy1', F1cly)
print('Fy2', F2cly)

print('Teoric')

print('F', i1*i2*mu0/pi/2/5)
