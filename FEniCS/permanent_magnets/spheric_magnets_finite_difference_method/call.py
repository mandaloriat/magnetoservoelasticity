from dolfin import *
import numpy as np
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

print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]
#interactive()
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
murel=1.05#suscettivita'
mu1=murel*mu0#permeabilita' nel magnete
mu_val=[0,mu1,mu1,mu0, mu0]
help = np.asarray(subdomains.array(), dtype=np.int32)
mu.vector()[:] = np.choose(help, mu_val)

xv=Constant([1,0,0])
yv=Constant([0,1,0])
zv=Constant([0,0,1])

#costruisco il campo di magnetizzazione permanente
mr1=Function(V1)
br=1.43
mrt=br/mu1

#mr_0=[0, mrt, 0, 0, 0]


#for cell_no in range(len(subdomains.array())):
#    subdomain_no = subdomains.array()[cell_no]
#    mr1.vector()[cell_no*3] = mr_0[subdomain_no] 
#    mr1.vector()[cell_no*3+1] = mr_1[subdomain_no] 
#    mr1.vector()[cell_no*3+2] = mr_2[subdomain_no] 
    

#mr_0=[0, 0, -mrt, 0, 0]
#mr2=Function(V1)
#for cell_no in range(len(subdomains.array())):
#    subdomain_no = subdomains.array()[cell_no]
#    mr2.vector()[cell_no*3] = mr_0[subdomain_no] 
#    mr2.vector()[cell_no*3+1] = mr_1[subdomain_no] 
#    mr2.vector()[cell_no*3+2] = mr_2[subdomain_no] 
    
    
mr_0=[0, mrt, -mrt, 0, 0]
mr_1=[0, 0, 0, 0, 0]
mr_2=[0, 0, 0, 0, 0]
mr=Function(V1)
#for cell_no in range(len(subdomains.array())):
#    subdomain_no = subdomains.array()[cell_no]
#    mr.vector()[cell_no*3] = mr_0[subdomain_no] 
#    mr.vector()[cell_no*3+1] = mr_1[subdomain_no] 
#    mr.vector()[cell_no*3+2] = mr_2[subdomain_no]
mr.vector()[0:len(mr.vector())-2:3] = np.choose(help, mr_0)
mr.vector()[1:len(mr.vector())-1:3] = np.choose(help, mr_1)
mr.vector()[2:len(mr.vector()):3] = np.choose(help, mr_2)
fid = File("mr.pvd")
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)


lhs = (inner(rot(ua), rot(va))/mu +\
       inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
a = assemble(lhs)
rhs = inner(rot(va),mr)* dx()
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
h=B/mu-mr
Br=mu*mr
W=inner((B-Br),(B-Br))/2/mu
Wc=inner((h+mr),(h+mr))*mu/2

#energia iniziale
Wi=assemble(W*dx())#primo passo per la sfera a
Wci=assemble(Wc*dx())#primo passo per la sfera a

ds=1e-6




#sposto lungo x
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [ds , 0. , 0.]
	
Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a
dW=Wf-Wi
dWc=Wcf-Wci
F=-dW/ds
Fc=dWc/ds

print("Wi", Wi)
print("Wci", Wci)
print("Wf", Wf)
print("Wcf", Wcf)
print("Fx", F)
print("Fx(c)") , Fc

#lo riporto indietro
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [-ds , 0. , 0.]
#sposto lungo y
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , ds , 0.]
	
Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a
dW=Wf-Wi
dWc=Wcf-Wci
F=-dW/ds
Fc=dWc/ds

print("Wi", Wi)
print("Wci", Wci)
print("Wf", Wf)
print("Wcf", Wcf)
print("Fy", F)
print("Fy(c)") , Fc

#lo riporto indietro
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , -ds , 0.]
#sposto lungo y
help=Int1.data().array('parent_vertex_indices',0)
mesh.coordinates()[help] += [0. , 0. , ds]
	
Wf=assemble(W*dx())#primo passo per la sfera a
Wcf=assemble(Wc*dx())#primo passo per la sfera a
dW=Wf-Wi
dWc=Wcf-Wci
F=-dW/ds
Fc=dWc/ds

print("Wi", Wi)
print("Wci", Wci)
print("Wf", Wf)
print("Wcf", Wcf)
print("Fz", F)
print("Fz(c)") , Fc