# Magnetoservoelasticity

A comprehensive **FEniCS-based finite element method (FEM) suite** for simulating **magnetoservoelastic systems** with support for mixed-physics simulations including:

- **Electrostatics** — Electric potential and current distribution (Poisson equations)
- **Magnetostatics** — Magnetic field generation from currents and permanent magnets
- **Permanent magnets** — Multi-configuration permanent magnet behavior
- **Magnetomechanics** — Force and torque calculations via Maxwell stress tensor

## Features

✨ **Modular Design** — Clean separation of concerns with reusable core library  
🔄 **Multi-Physics Coupling** — Compose simulations to investigate electromagnetic-mechanical interactions  
⚡ **Parallel Computing** — MPI support for large-scale problems  
📊 **Visualization Ready** — Native output to ParaView (.pvd/.vtu)  
🧪 **Research-Grade** — Sophisticated physics implementation tested across diverse geometries  

## Quick Start

### Installation

```bash
# Clone the repository
git clone https://github.com/mandaloriat/magnetoservoelasticity.git
cd magnetoservoelasticity

# Install in development mode (requires FEniCS)
pip install -e .

# For development with tests and documentation
pip install -e ".[dev]"
```

### Requirements

- **Python** ≥ 3.8
- **FEniCS** ≥ 2019.1.0
- **NumPy** ≥ 1.19.0
- **MPI4Py** ≥ 3.0.0 (for parallel computing)

### Running Your First Simulation

```python
from magnetoservoelasticity.simulations import MagnetostatiSolver

# Load mesh
mesh = Mesh("path/to/mesh.xml")

# Define current density (A/m²)
J_density = 1e6

# Create and run solver
solver = MagnetostatiSolver(mesh, J_density)
B_field = solver.solve()

# Export results
solver.export_results("output.pvd")
```

## Project Structure

```
magnetoservoelasticity/
├── magnetoservoelasticity/
│   ├── core/              # Shared utilities (mesh, solver, output)
│   ├── simulations/       # Pre-built simulation classes
│   ├── geometries/        # Mesh definitions and Gmsh templates
│   └── __init__.py
├── tests/                 # Test suite
├── examples/              # Example scripts and workflows
├── docs/                  # Documentation (Sphinx)
├── pyproject.toml         # Package metadata and build config
└── README.md
```

## Key Modules

### `core` — Shared Utilities
- `mesh_loader()` — Load FEniCS mesh + subdomain definitions
- `SolverConfig` — Unified solver configuration (preconditioner, tolerances, etc.)
- `assemble_and_solve()` — Unified variational form assembly + solve
- `OutputWriter` — Handle VTK/HDF5 output consistently

### `simulations` — Domain-Specific Solvers
- `ElectrostatiSolver` — Poisson equation for electric potential
- `MagnetostatiSolver` — Vector potential for magnetic fields
- `PermanentMagnetSolver` — Magnetostatic with permanent magnets
- `CoupledSimulation` — Compose multiple physics domains

### `geometries` — Mesh & Geometry Tools
Pre-defined geometries for common problems:
- Single/multiple current-carrying wires
- Coil configurations
- Permanent magnet arrays
- Actuator components

## Examples

See [examples/](examples/) for detailed workflows:
- `01_simple_wire.py` — Single current-carrying wire (magnetostatics)
- `02_coil_system.py` — Multi-turn coil field simulation
- `03_force_calculation.py` — Maxwell stress tensor + force computation
- `04_coupled_actuator.py` — Electromagnetic + mechanical coupling

## Documentation

Full API documentation and theory guide: [docs/](docs/)

Build locally:
```bash
cd docs
make html
open _build/html/index.html
```

## Status

- ✅ **Refactored** — Python 3 compatible, modularized core library (v0.2.0-dev)
- ⏳ **In Development** — Additional features, comprehensive testing
- 📚 **Research-Grade** — Physics validated across multiple publications

## Contributing

Contributions welcome! See [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines.

## License

MIT License — See [LICENSE](LICENSE)

## Citation

If you use this software in your research, please cite:

```bibtex
@software{ricucci2024magnetoservoelasticity,
  title={Magnetoservoelasticity: Mixed-Physics FEM Suite},
  author={Ricucci, Mattia},
  year={2024},
  url={https://github.com/mandaloriat/magnetoservoelasticity}
}
```

## Support

- 📧 Issues & Questions: [GitHub Issues](https://github.com/mandaloriat/magnetoservoelasticity/issues)
- 💬 Discussions: [GitHub Discussions](https://github.com/mandaloriat/magnetoservoelasticity/discussions)