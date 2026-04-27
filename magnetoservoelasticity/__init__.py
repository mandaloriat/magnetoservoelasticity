"""
Magnetoservoelasticity: FEniCS-based mixed-physics simulation suite

This package provides tools for simulating magnetoservoelastic systems using
the FEniCS finite element library, supporting electrostatics, magnetostatics,
permanent magnets, and coupled electromagnetic-mechanical simulations.

Key modules:
- core: Shared utilities for mesh handling, solver configuration, and output
- simulations: Pre-built simulation classes and workflows
- geometries: Geometric definitions and mesh generation tools
"""

__version__ = "0.2.0-dev"
__author__ = "Mattia Ricucci"

# Import core components
try:
    from .core import *
except ImportError as e:
    import warnings
    warnings.warn(f"Failed to import core module: {e}")

__all__ = ["__version__", "__author__"]
