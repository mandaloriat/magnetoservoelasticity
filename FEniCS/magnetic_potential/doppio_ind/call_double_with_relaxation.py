from dolfin import *
mesh = Mesh("mesh.xml")
subdomains = MeshFunction("size_t", mesh, "mesh_physical_region.xml")
boundaries = MeshFunction("size_t", mesh, "mesh_facet_region.xml")
#plot(boundaries)
Out = SubMesh(mesh, subdomains, 1)
Mid = SubMesh(mesh, subdomains, 2)
Int = SubMesh(mesh, subdomains, 3)
#plot(Int)
#plot(Mid)
#plot(Out)
#interactive()
print("Number of vertices: ", mesh.num_vertices())
print("Number of facets: ", mesh.num_facets())
print("Number of cells: ", mesh.num_cells())
dse = ds[boundaries]
dx = dx[subdomains]
dsi = Measure('dS')[boundaries]
#interactive()

VN = FunctionSpace(mesh, "N1curl", 1)
VL = FunctionSpace(mesh, "Lagrange", 1)
VM = VN #* VL              #####################################################
n = FacetNormal(mesh)
mu0=4*pi*0.0000001# la permeabilita' nel vuoto
mu0_inv=1/mu0
for indice in range(1,2):
 for indice2 in range(1,2): 
  Ni=1000*indice2#numero di spire
  Ne=1000*indice2#numero di spire
  h=25.#lunghezza avvolgimento
  ri=1.#raggio cilindro interno
  re=1.5#raggio cilindro esterno
  ii=-0.001*indice#Ampere
  ie=0.003*indice#Ampere
  Ji= Constant([0., 0., Ni*ii/h])
  Je= Constant([0., 0., Ne*ie/h])
  vai = TestFunction(VM)       #####################################################
  uai = TrialFunction(VM)      #####################################################
  vae = TestFunction(VM)       #####################################################
  uae = TrialFunction(VM)      #####################################################
  #(vai, vpi) = split(vi)      #####################################################
  #(uai, upi) = split(ui)      #####################################################
  #(vae, vpe) = split(ve)      #####################################################
  #(uae, upe) = split(ue)      #####################################################
  Ai = Function(VM)
  Ae = Function(VM)
  
  ### nota: ho messo un parametro di rilassamento epsilon
  epsilon = mu0
  lhsi = (mu0_inv*inner(rot(uai), rot(vai))) * dx(1) +\
       (mu0_inv*inner(rot(uai), rot(vai)))* dx(2)  +\
       (mu0_inv*inner(rot(uai), rot(vai)))* dx(3)
  lhse = (mu0_inv*inner(rot(uae), rot(vae))) * dx(1) +\
       (mu0_inv*inner(rot(uae), rot(vae)))* dx(2)  +\
       (mu0_inv*inner(rot(uae), rot(vae)))* dx(3)
  #lhsi = (mu0_inv*inner(rot(uai), rot(vai)) +\
       #inner(grad(vpi), uai) + inner(vai, grad(upi)) ) * dx(1) +\
       #(mu0_inv*inner(rot(uai), rot(vai)) +\
       #inner(grad(vpi), uai) + inner(vai, grad(upi)) )* dx(2)  +\
       #(mu0_inv*inner(rot(uai), rot(vai)) +\
       #inner(grad(vpi), uai) + inner(vai, grad(upi)) )* dx(3)
  #lhse = (mu0_inv*inner(rot(uae), rot(vae)) +\
       #inner(grad(vpe), uae) + inner(vae, grad(upe)) ) * dx(1) +\
       #(mu0_inv*inner(rot(uae), rot(vae)) +\
       #inner(grad(vpe), uae) + inner(vae, grad(upe)) )* dx(2)  +\
       #(mu0_inv*inner(rot(uae), rot(vae)) +\
       #inner(grad(vpe), uae) + inner(vae, grad(upe)) )* dx(3)
  rhse = inner(avg(vae), cross(n('+'),Je)) * dsi(1) +\
       inner(avg(vae), cross(n('+'),Je)) * dsi(2)
  rhsi = inner(avg(vai), cross(n('+'),Ji)) * dsi(3) +\
       inner(avg(vai), cross(n('+'),Ji)) * dsi(4)
  ai = assemble(lhsi)
  bi = assemble(rhsi)
  ae = assemble(lhse)
  be = assemble(rhse)
  solve(ai, Ai.vector(), bi)
  solve(ae, Ae.vector(), be)

  VL = VectorFunctionSpace(mesh, "Lagrange", 1)
  #(Asi, p_i) = split(Ai)
  Asi = Ai
  Bi = rot(Asi)
  BLi = project(Bi, VL)
  #(Ase, p_e) = split(Ae)
  Ase = Ae
  Be = rot(Ase)
  BLe = project(Be, VL)
  B = Bi+Be
  BL = project(B, VL)
  z=Constant([0., 0., 1.])
  phivii = inner(Bi,z) * dx(3)
  Phivii = assemble(phivii)
  Liiteo = 10*mu0*pi*ri*ri*Ni*Ni/(9*ri+10*h)
  Lii = Phivii*Ni/ii/h
  errii=(Lii-Liiteo)/Lii*100
  
  
  phivee = inner(Be,z) * dx(3) + inner(Be,z) * dx(2)
  Phivee = assemble(phivee)
  Leeteo = 10*mu0*pi*re*re*Ne*Ne/(9*re+10*h)
  Lee = Phivee*Ne/ie/h
  erree=(Lee-Leeteo)/Lee*100
  
  
  phivei= inner(BLe,z) * dx(3)
  Phivei = assemble(phivei)
  Leiteo = 10*mu0*pi*ri*ri*Ni*Ne/(9*re+10*h)
  Lei = Phivei*Ni/ie/h
  errei = (Lei-Leiteo)/Lei*100
  phivie= inner(BLi,z) * dx(3) + inner(BLi,z) * dx(2)
  Phivie = assemble(phivie)
  Lieteo = 10*mu0*pi*ri*ri*Ni*Ne/(9*re+10*h)
  Lie = Phivie*Ne/ii/h
  errie = (Lie-Lieteo)/Lie*100
  print('auto - interno')
  print('Com : ', Lii , '          vs          Teo : ' , Liiteo)
  print('errore ', errii , '%')
  print('auto - esterno')
  print('Com : ', Lee , '          vs          Teo : ' , Leeteo)
  print('errore ', erree , '%')
  print('mutua (esterno su interno)')
  print('Com : ', Lei , '          vs          Teo : ' , Leiteo)
  print('errore ', errei , '%')
  print('mutua (interno su esterno)')
  print('Com : ', Lie , '          vs          Teo : ' , Lieteo)
  print('errore ', errie , '%')
#print(pi*ri*ri*mu0*Ni*ii)
#print(Phivee)
#print(pi*re*re*mu0*Ne*ie)
#fid = File("Bi.pvd")
#fid << BLi
#fid = File("Be.pvd")
#fid << BLe
#fid = File("B.pvd")
#fid << BL
#fid << AL
#plot(Bi)
#plot(Be)
#plot(AL,title="Potenziale magnetico vettoriale A proiettato")
#plot(HL,title="Campo magnetico B=rot(A) proiettato")
#interactive()
