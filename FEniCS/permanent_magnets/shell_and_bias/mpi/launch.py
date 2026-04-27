import numpy
from subprocess import call
import datetime
from dolfin import *
#NB dati da inserire in mm!
numproc=4 #numero di processori
ra=30. #raggio interno shell transformation
rb=50. #raggio esterno shell transformation
rmax=15.#raggio delle superfici per maxwell
res1=0.25 #raffinamento mesh su shell magnet
res2=0.15#raffinamento mesh su bias magnet
res3=4. #raffinamento mesh su superficie interna shell transformation
res4=5. #raffinamento mesh su superficie esterna shell transformation
resm=1. #raffinamento mesh su superficie per maxwell
#oro = 0. #offset orizzontale
#offset= numpy.arange(5.6,5.7,0.1)#vettore di offset
oro=0
offset= numpy.arange(6.0,6.1,0.1)
print(list_linear_solver_methods())
print(list_krylov_solver_preconditioners())
solver = input('Please choose the solver you want to try (type correctly!)\n')
precond = input('Please choose the preconditioner (write \'no\' if not used)\n')

with open('RESULTS/FORCES.dat', 'a') as fid0:
	i = datetime.datetime.now()
	fid0.write("\n#####################################\n%s\nNUOVO CALCOLO INIZIATO\n#####################################\n" % i)
for offindex in range(len(offset)):
	###scrivo i dati che serviranno al solutore (tempfloatdata.dat, tempstrdata.dat)
	with open('DATA/tempfloatdata.dat', 'w') as fidtemp:
		fidtemp.write("%.2f\n%.2f\n%.2f" % (offset[offindex] , ra , rb))
	with open('DATA/tempstrdata.dat', 'w') as fidtemp:
		fidtemp.write(solver +" "+ precond)
	### impongo l'offset nel file input di gmsh, genero e converto la mesh
	newline1='DefineConstant[ off = {(- %.4f)*mm, Label \"offset\", Path \"Gmsh/Parameters\"}];\n' % offset[offindex]
	newline2='DefineConstant[ ra = {(%.4f)*mm, Label \"ra\", Path \"Gmsh/Parameters\"}];\n' % ra
	newline3='DefineConstant[ rb = {(%.4f)*mm, Label \"rb\", Path \"Gmsh/Parameters\"}];\n' % rb
	newline4='DefineConstant[ res1 = {(%.4f)*mm, Label \"resolution of the shell\", Path \"Gmsh/Parameters\"}];\n' % res1
	newline5='DefineConstant[ res2 = {(%.4f)*mm, Label \"resolution of the bias\", Path \"Gmsh/Parameters\"}];\n' % res2
	newline6='DefineConstant[ res3 = {(%.4f)*mm, Label \"resolution of the inner boundary\", Path \"Gmsh/Parameters\"}];\n' % res3
	newline7='DefineConstant[ res4 = {(%.4f)*mm, Label \"resolution of the outer boundary\", Path \"Gmsh/Parameters\"}];\n' % res4
	newline8='DefineConstant[ rmax = {(%.4f)*mm, Label "r maxwell", Path "Gmsh/Parameters"}];\n' % rmax
	newline9='DefineConstant[ resm = {(%.4f)*mm, Label "resolution of the maxwell surface", Path "Gmsh/Parameters"}];\n' % resm
	newline10='DefineConstant[ oro  = {(%.4f)*mm   , Label "orizontal offset", Path "Gmsh/Parameters"}];\n' % oro
	with open('DATA/model.geo') as fid:
		lines = fid.readlines()
	lines[1] = lines[1].replace(lines[1], newline1)
	lines[2] = lines[2].replace(lines[2], newline2)
	lines[3] = lines[3].replace(lines[3], newline3)
	lines[4] = lines[4].replace(lines[4], newline4)
	lines[5] = lines[5].replace(lines[5], newline5)
	lines[6] = lines[6].replace(lines[6], newline6)
	lines[7] = lines[7].replace(lines[7], newline7)
	lines[8] = lines[8].replace(lines[8], newline8)
	lines[9] = lines[9].replace(lines[9], newline9)
	lines[10] = lines[10].replace(lines[10], newline10)
	with open('DATA/model.geo', 'w') as fid2:
		for line in lines:
			fid2.write(line)
	#call(["gmsh" , "DATA/model.geo" , "-3", "-optimize"])
	#call(["dolfin-convert" , "DATA/model.msh" , "BIN/mesh.xml"])
	#call(["python" , "BIN/preproc.py"])
	call(["mpirun" ,  "-np" ,  str(numproc) , "python" , "BIN/proc2.py"])
	call(["python" , "BIN/postproc.py"])
#call(["python" , "DATA/doge.py"])
