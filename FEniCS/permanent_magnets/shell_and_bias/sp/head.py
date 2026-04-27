import numpy
from subprocess import call
import datetime
offset= numpy.arange(5.,7.1,0.1)
with open('RESULTS/FORCES.dat', 'a') as fid0:
	i = datetime.datetime.now()
	fid0.write("\n#####################################\n%s\nNUOVO CALCOLO INIZIATO\n#####################################\n" % i)
for offindex in range(len(offset)):

	### impongo l'offset nel file input di gmsh, genero e converto la mesh
	offstring = "%.2f" % offset[offindex]
	newline='DefineConstant[ off = {(-'+offstring+'-2.)*0.001, Label \"offset\", Path \"Gmsh/Parameters\"}];\n'
	with open('DATA/model.geo') as fid:
		lines = fid.readlines()
	lines[0] = lines[0].replace(lines[0], newline)
	with open('DATA/model.geo', 'w') as fid2:
		for line in lines:
			fid2.write(line)
	call(["gmsh" , "DATA/model.geo" , "-3", "-optimize"])
	call(["dolfin-convert" , "DATA/model.msh" , "BIN/mesh.xml"])
	
	
	###scrivo il dato per maxwell su un file ("tempoffsetdata.dat")
	with open('DATA/tempoffsetdata.dat', 'w') as fidtemp:
		fidtemp.write("%.2f" % offset[offindex])
		
		
	### chiamo il solutore
	call(["python" , "BIN/call_with_boundary.py"])
call(["python" , "DATA/doge.py"])
