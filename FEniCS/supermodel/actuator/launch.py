import numpy as np
from subprocess import call
import datetime
from dolfin import *
numproc=4 #numero di processori


v_offset=np.arange(6.0,6.25,0.05)
o_offset=0
alfa=0.0

for offindex in range(len(v_offset)):
  ### impongo l'offset nel file input di gmsh, genero e converto la mesh
  newline1='DefineConstant[ sm_c_off = {(%.4f)*mm, Label "vertical offset", Path "Gmsh/Parameters"}];\n' % v_offset[offindex]
  newline2='DefineConstant[ or_off = {(%.4f)*mm, Label "verctical offset", Path "Gmsh/Parameters"}];\n' % o_offset
  newline3='DefineConstant[ alfa = {(%.4f)*Pi/180, Label "angle of rotation", Path "Gmsh/Parameters"}];\n' %alfa
  with open('geometry/nocoil_model.geo') as fid:
    lines = fid.readlines()
    lines[1] = lines[1].replace(lines[1], newline1)
    lines[2] = lines[2].replace(lines[2], newline2)
    lines[3] = lines[3].replace(lines[3], newline3)
  with open('geometry/nocoil_model.geo', 'w') as fid2:
    for line in lines:
        fid2.write(line)

  #SCELTA DEI SOLUTORI
  print(list_linear_solver_methods())
  print(list_krylov_solver_preconditioners())

  #solver = input('Please choose the solver you want to try (type correctly!)\n')
  #precond = input('Please choose the preconditioner (write \'no\' if not used)\n')
  solver = 'bicgstab'
  precond = 'hypre_amg'

  with open('data/tempstrdata.dat', 'w') as fidtemp:
    fidtemp.write(solver +" "+ precond)

  with open('data/tempfloatdata.dat', 'w') as fidtemp:
    fidtemp.write("%.2f\n%.2f\n%.2f\n" % (v_offset[offindex], o_offset,alfa))
    
    
  with open('results/forces.dat', 'a') as fid0:
    i = datetime.datetime.now()
    fid0.write("\n#####################################\n%s\nNUOVO CALCOLO INIZIATO\n#####################################\n" % i)
    fid0.write("x = %4f mm\n" % o_offset)
    fid0.write("z = %4f mm\n" % v_offset[offindex])
    fid0.write("a = %4f degrees\n" % alfa)

  call(["gmsh" , "geometry/nocoil_model.geo" , "-3", "-optimize"])
  call(["dolfin-convert" , "geometry/nocoil_model.msh" , "geometry/mesh.xml"])
  call(["python" , "bin/preproc.py"])
  call(["mpirun" ,  "-np" ,  str(numproc) , "python" , "bin/proc.py"])
  call(["python" , "bin/postproc.py"])


  with open('results/forces.dat', 'a') as fid0:
    i = datetime.datetime.now()
    fid0.write("\n#####################################\n%s\nTERMINATO\n#####################################\n" % i)


















v_offset=6.1
o_offset=np.arange(-.1,.15,.05)
alfa=0.0

for offindex in range(len(o_offset)):
  ### impongo l'offset nel file input di gmsh, genero e converto la mesh
  newline1='DefineConstant[ sm_c_off = {(%.4f)*mm, Label "vertical offset", Path "Gmsh/Parameters"}];\n' % v_offset
  newline2='DefineConstant[ or_off = {(%.4f)*mm, Label "verctical offset", Path "Gmsh/Parameters"}];\n' % o_offset[offindex]
  newline3='DefineConstant[ alfa = {(%.4f)*Pi/180, Label "angle of rotation", Path "Gmsh/Parameters"}];\n' %alfa
  with open('geometry/nocoil_model.geo') as fid:
    lines = fid.readlines()
    lines[1] = lines[1].replace(lines[1], newline1)
    lines[2] = lines[2].replace(lines[2], newline2)
    lines[3] = lines[3].replace(lines[3], newline3)
  with open('geometry/nocoil_model.geo', 'w') as fid2:
    for line in lines:
        fid2.write(line)

  #SCELTA DEI SOLUTORI
  print(list_linear_solver_methods())
  print(list_krylov_solver_preconditioners())

  #solver = input('Please choose the solver you want to try (type correctly!)\n')
  #precond = input('Please choose the preconditioner (write \'no\' if not used)\n')
  solver = 'bicgstab'
  precond = 'hypre_amg'

  with open('data/tempstrdata.dat', 'w') as fidtemp:
    fidtemp.write(solver +" "+ precond)

  with open('data/tempfloatdata.dat', 'w') as fidtemp:
    fidtemp.write("%.2f\n%.2f\n%.2f\n" % (v_offset, o_offset[offindex],alfa))
    
    
  with open('results/forces.dat', 'a') as fid0:
    i = datetime.datetime.now()
    fid0.write("\n#####################################\n%s\nNUOVO CALCOLO INIZIATO\n#####################################\n" % i)
    fid0.write("x = %4f mm\n" % o_offset[offindex])
    fid0.write("z = %4f mm\n" % v_offset)
    fid0.write("a = %4f degrees\n" % alfa)

  call(["gmsh" , "geometry/nocoil_model.geo" , "-3", "-optimize"])
  call(["dolfin-convert" , "geometry/nocoil_model.msh" , "geometry/mesh.xml"])
  call(["python" , "bin/preproc.py"])
  call(["mpirun" ,  "-np" ,  str(numproc) , "python" , "bin/proc.py"])
  call(["python" , "bin/postproc.py"])


  with open('results/forces.dat', 'a') as fid0:
    i = datetime.datetime.now()
    fid0.write("\n#####################################\n%s\nTERMINATO\n#####################################\n" % i)











v_offset=6.1
o_offset=0
alfa=np.arange(-1,1.5,.5)

for offindex in range(len(alfa)):
  ### impongo l'offset nel file input di gmsh, genero e converto la mesh
  newline1='DefineConstant[ sm_c_off = {(%.4f)*mm, Label "vertical offset", Path "Gmsh/Parameters"}];\n' % v_offset
  newline2='DefineConstant[ or_off = {(%.4f)*mm, Label "verctical offset", Path "Gmsh/Parameters"}];\n' % o_offset
  newline3='DefineConstant[ alfa = {(%.4f)*Pi/180, Label "angle of rotation", Path "Gmsh/Parameters"}];\n' %alfa[offindex]
  with open('geometry/nocoil_model.geo') as fid:
    lines = fid.readlines()
    lines[1] = lines[1].replace(lines[1], newline1)
    lines[2] = lines[2].replace(lines[2], newline2)
    lines[3] = lines[3].replace(lines[3], newline3)
  with open('geometry/nocoil_model.geo', 'w') as fid2:
    for line in lines:
        fid2.write(line)

  #SCELTA DEI SOLUTORI
  print(list_linear_solver_methods())
  print(list_krylov_solver_preconditioners())

  #solver = input('Please choose the solver you want to try (type correctly!)\n')
  #precond = input('Please choose the preconditioner (write \'no\' if not used)\n')
  solver = 'bicgstab'
  precond = 'hypre_amg'

  with open('data/tempstrdata.dat', 'w') as fidtemp:
    fidtemp.write(solver +" "+ precond)

  with open('data/tempfloatdata.dat', 'w') as fidtemp:
    fidtemp.write("%.2f\n%.2f\n%.2f\n" % (v_offset, o_offset,alfa[offindex]))
    
    
  with open('results/forces.dat', 'a') as fid0:
    i = datetime.datetime.now()
    fid0.write("\n#####################################\n%s\nNUOVO CALCOLO INIZIATO\n#####################################\n" % i)
    fid0.write("x = %4f mm\n" % o_offset)
    fid0.write("z = %4f mm\n" % v_offset)
    fid0.write("a = %4f degrees\n" % alfa[offindex])

  call(["gmsh" , "geometry/nocoil_model.geo" , "-3", "-optimize"])
  call(["dolfin-convert" , "geometry/nocoil_model.msh" , "geometry/mesh.xml"])
  call(["python" , "bin/preproc.py"])
  call(["mpirun" ,  "-np" ,  str(numproc) , "python" , "bin/proc.py"])
  call(["python" , "bin/postproc.py"])


  with open('results/forces.dat', 'a') as fid0:
    i = datetime.datetime.now()
    fid0.write("\n#####################################\n%s\nTERMINATO\n#####################################\n" % i)


call(["sudo", "shutdown", "-h", "now"])
