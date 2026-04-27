#!/usr/bin/env python3
"""Quick syntax validation of all migrated Python files."""

import py_compile
import glob
import os
from pathlib import Path

def validate_syntax(filepath):
    """Check if a Python file has valid syntax."""
    try:
        py_compile.compile(filepath, doraise=True)
        return True, "OK"
    except py_compile.PyCompileError as e:
        return False, str(e)

def main():
    """Validate all Python files."""
    project_root = Path('.')
    fenics_dirs = [
        'FEniCS/electric_potential',
        'FEniCS/magnetic_potential',
        'FEniCS/permanent_magnets',
        'FEniCS/supermodel',
        'Gmsh'
    ]
    
    python_files = []
    for directory in fenics_dirs:
        pattern = os.path.join(directory, '**', '*.py')
        python_files.extend(glob.glob(pattern, recursive=True))
    
    python_files = [f for f in python_files if not f.endswith('.py~')]
    
    print(f"Validating {len(python_files)} Python files for syntax errors\n")
    
    valid = 0
    invalid = 0
    errors = []
    
    for filepath in sorted(python_files):
        is_valid, status = validate_syntax(filepath)
        if is_valid:
            valid += 1
        else:
            invalid += 1
            errors.append((filepath, status))
            print(f"❌ {filepath}: {status[:100]}")
    
    print(f"\n{'='*60}")
    print(f"Summary:")
    print(f"  Valid:   {valid} files")
    print(f"  Invalid: {invalid} files")
    print(f"  Total:   {len(python_files)} files")
    if errors:
        print(f"\nFiles with errors:")
        for fp, err in errors:
            print(f"  - {fp}")
    print(f"{'='*60}")
    
    return invalid == 0

if __name__ == '__main__':
    success = main()
    exit(0 if success else 1)
