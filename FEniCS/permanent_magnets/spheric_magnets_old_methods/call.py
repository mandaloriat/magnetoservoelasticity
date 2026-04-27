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
plot(Int1)
plot(Int2)
plot(Mid1)
plot(Mid2)
interactive()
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
helpv = np.asarray(subdomains.array(), dtype=np.int32)
mu.vector()[:] = np.choose(helpv, mu_val)

xv=Constant([1,0,0])
yv=Constant([0,1,0])
zv=Constant([0,0,1])

#costruisco il campo di magnetizzazione permanente
mr1=Function(V1)
br=1.43
mrt=br/mu1

mr_0=[0, mrt, -mrt, 0, 0]
mr_1=[0, 0, 0, 0, 0]
mr_2=[0, 0, 0, 0, 0]

mr=Function(V1)
mr.vector()[0:len(mr.vector())-2:3] = np.choose(helpv, mr_0)
mr.vector()[1:len(mr.vector())-1:3] = np.choose(helpv, mr_1)
mr.vector()[2:len(mr.vector()):3] = np.choose(helpv, mr_2)
plot(mr)
interactive()
v = TestFunction(VM)
u = TrialFunction(VM)
(va, vp) = split(v)
(ua, up) =split(u)
A = Function(VM)
lhs = (inner(rot(ua), rot(va))/mu +\
       inner(grad(vp), ua) + inner(va, grad(up)) ) * dx()
a = assemble(lhs)


#calcolo il campo dovuto alla magnetizzazione del primo magnete
#rhs = inner(rot(va),mr1)* dx()
#b = assemble(rhs)
#solve(a, A.vector(), b)
#(As, p) = split(A)
#B1 = rot(As)
#BL1=project(B1 , VV)
#fid = File("B1.pvd")
#fid << BL1


#calcolo il campo dovuto alla magnetizzazione del secondo magnete
#rhs = inner(rot(va),mr2)* dx()
#b = assemble(rhs)
#solve(a, A.vector(), b)
#(As, p) = split(A)
#B2 = rot(As)
#BL2=project(B2 , VV)
#fid = File("B2.pvd")
#fid << BL2


#invece calcolando il problema completo
rhs = inner(rot(va),mr)* dx()
b = assemble(rhs)
solve(a, A.vector(), b)
(As, p) = split(A)
B = rot(As)
BL=project(B , VV)
fid = File("Btot.pvd")
fid << BL

#H1=B1/mu-mr1
#H2=B2/mu-mr2
H=B/mu-mr




#Forza totale (metodo delle cariche)
rho=mu*mr
fch=jump(rho,n)*avg(H)
fch1xa=assemble(inner(xv,fch)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fch1ya=assemble(inner(yv,fch)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fch1za=assemble(inner(zv,fch)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fch2xa=assemble(inner(xv,fch)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))
fch2ya=assemble(inner(yv,fch)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))
fch2za=assemble(inner(zv,fch)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))


#Forza totale (metodo delle cariche 2)
fch=-jump(mu*H,n)*avg(H)
fch1xb=assemble(inner(xv,fch)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fch1yb=assemble(inner(yv,fch)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fch1zb=assemble(inner(zv,fch)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fch2xb=assemble(inner(xv,fch)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))
fch2yb=assemble(inner(yv,fch)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))
fch2zb=assemble(inner(zv,fch)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))



#Forza totale (metodo delle correnti)
js=-cross(n('+'),jump(mr))
fcu=cross(js,avg(B))
fcu1xa=assemble(inner(xv,fcu)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fcu1ya=assemble(inner(yv,fcu)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fcu1za=assemble(inner(zv,fcu)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fcu2xa=assemble(inner(xv,fcu)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))
fcu2ya=assemble(inner(yv,fcu)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))
fcu2za=assemble(inner(zv,fcu)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))


#Forza totale (metodo delle correnti 2)
js=-cross(n('+'),jump(mr))
fcu=cross(js,avg(B))
fcu1xb=assemble(inner(xv,fcu)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fcu1yb=assemble(inner(yv,fcu)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fcu1zb=assemble(inner(zv,fcu)*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fcu2xb=assemble(inner(xv,fcu)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))
fcu2yb=assemble(inner(yv,fcu)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))
fcu2zb=assemble(inner(zv,fcu)*(dsi(20)+dsi(21)+dsi(22)+dsi(23)+dsi(24)+dsi(25)+dsi(26)+dsi(27)))


#Forza totale (metodo di Maxwell)

T=outer(B,B)/mu-Identity(3)*inner(B,B)/mu/2
T2=T*n
fmax1xa=assemble(inner(xv,T2)*(dse(1)+dse(2)+dse(3)+dse(4)+dse(5)))+assemble(inner(xv,T2('+'))*dsi(6))
fmax1ya=assemble(inner(yv,T2)*(dse(1)+dse(2)+dse(3)+dse(4)+dse(5)))+assemble(inner(yv,T2('+'))*dsi(6))
fmax1za=assemble(inner(zv,T2)*(dse(1)+dse(2)+dse(3)+dse(4)+dse(5)))+assemble(inner(zv,T2('+'))*dsi(6))
fmax2xa=assemble(inner(xv,T2)*(dse(7)+dse(8)+dse(9)+dse(10)+dse(11)))+assemble(inner(xv,T2('-'))*dsi(6))
fmax2ya=assemble(inner(yv,T2)*(dse(7)+dse(8)+dse(9)+dse(10)+dse(11)))+assemble(inner(yv,T2('-'))*dsi(6))
fmax2za=assemble(inner(zv,T2)*(dse(7)+dse(8)+dse(9)+dse(10)+dse(11)))+assemble(inner(zv,T2('-'))*dsi(6))


#Forza totale (metodo di Maxwell)


fmax1xb=assemble(inner(xv,T2('+'))*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fmax1yb=assemble(inner(yv,T2('+'))*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fmax1zb=assemble(inner(zv,T2('+'))*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fmax2xb=assemble(inner(xv,T2('+'))*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fmax2yb=assemble(inner(yv,T2('+'))*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))
fmax2zb=assemble(inner(zv,T2('+'))*(dsi(12)+dsi(13)+dsi(14)+dsi(15)+dsi(16)+dsi(17)+dsi(18)+dsi(19)))

print('Charges')
print('F1x', fch1xa)
print('F1y', fch1ya)
print('F1z', fch1za)
print('F2x', fch2xa)
print('F2y', fch2ya)
print('F2z', fch2za)

print('Charges 2')
print('F1x', fch1xb)
print('F1y', fch1yb)
print('F1z', fch1zb)
print('F2x', fch2xb)
print('F2y', fch2yb)
print('F2z', fch2zb)

print('Currents')
print('F1x', fcu1xa)
print('F1y', fcu1ya)
print('F1z', fcu1za)
print('F2x', fcu2xa)
print('F2y', fcu2ya)
print('F2z', fcu2za)

print('Currents 2')
print('F1x', fcu1xb)
print('F1y', fcu1yb)
print('F1z', fcu1zb)
print('F2x', fcu2xb)
print('F2y', fcu2yb)
print('F2z', fcu2zb)

print('Maxwell')
print('F1x', fmax1xa)
print('F1y', fmax1ya)
print('F1z', fmax1za)
print('F2x', fmax2xa)
print('F2y', fmax2ya)
print('F2z', fmax2za)
