from dolfin import *

# Create mesh and define function space
mesh = UnitSquareMesh(10,10)
V = FunctionSpace(mesh, "Lagrange", 1)

# Define boundary conditions
u0 = Expression("1 + x[0]*x[0] + 2*x[1]*x[1]")

def u0_boundary(x, on_boundary):
    return on_boundary

bc = DirichletBC(V, u0, u0_boundary)

# Define variational problem
u = TrialFunction(V)
v = TestFunction(V)
f = Constant(-6.0)
a = inner(nabla_grad(u), nabla_grad(v))*dx
L = f*v*dx


#Solution parameters
prm=parameters["krylov_solver"]
prm["absolute_tolerance"]=1E-10
prm["relative_tolerance"]=1E-6
prm["maximum_iterations"]=1000
set_log_level(DEBUG)



# Compute solution
u = Function(V)
problem = LinearVariationalProblem(a, L, u, bc)
solver  = LinearVariationalSolver(problem)
solver.solve()
solver_parameters={"linear_solver": "cg",#gradiente coniugato come metodo (iterativo di risoluzione)
	           "preconditioner":"ilu"}#precondizionatore "Incomplete LU"

#Plot solution and mesh
plot(u)
plot(mesh)

#calcolo il gradiente (continuo,proiezione)
V_g = VectorFunctionSpace(mesh, "Lagrange" , 1)
w=TrialFunction(V_g)
v=TestFunction(V_g)
a=inner(w,v)*dx
L=inner(grad(u),v)*dx
grad_u=Function(V_g)
solve(a==L,grad_u)
plot(grad_u,title="gradiente")

interactive()
