#!/usr/bin/env python3
"""
Python 2 -> Python 3 migration script for magnetoservoelasticity project.
Handles:
- print statements (add parentheses)
- raw_input() -> input()
- mpi_comm_world() -> MPI.comm_world
"""

import os
import re
import glob
from pathlib import Path

def migrate_print_statements(content):
    """Convert print statements to function calls."""
    # Handle: print "text" -> print("text")
    # Handle: print 'text' -> print('text')
    # But avoid print(...) which is already correct
    
    # Match print followed by space and quoted string (not already with parens)
    pattern = r'\bprint\s+(["\'])(.*?)\1([,\s]|$)'
    
    def replacer(match):
        quote = match.group(1)
        text = match.group(2)
        rest = match.group(3)
        # Check if this print already has parentheses in the original
        return f'print({quote}{text}{quote}){rest}'
    
    # First pass: simple quoted strings
    content = re.sub(pattern, replacer, content, flags=re.DOTALL)
    
    # Second pass: print with variables/expressions without quotes
    # print "text", var -> print("text", var)
    content = re.sub(r'\bprint\s+([^(].*?)$', lambda m: f'print({m.group(1)})', content, flags=re.MULTILINE)
    
    # Clean up any double parentheses created
    content = re.sub(r'print\(\(', 'print(', content)
    
    return content

def migrate_raw_input(content):
    """Convert raw_input() to input()."""
    content = content.replace('raw_input(', 'input(')
    return content

def migrate_mpi_comm_world(content):
    """Convert mpi_comm_world() to MPI.comm_world."""
    # Replace function calls
    content = content.replace('mpi_comm_world()', 'MPI.comm_world')
    content = content.replace('mpi_comm_world(', 'MPI.comm_world')
    return content

def process_file(filepath):
    """Process a single Python file for Python 2->3 migration."""
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            original_content = f.read()
        
        content = original_content
        
        # Apply migrations
        content = migrate_print_statements(content)
        content = migrate_raw_input(content)
        content = migrate_mpi_comm_world(content)
        
        # Write back if changed
        if content != original_content:
            with open(filepath, 'w', encoding='utf-8') as f:
                f.write(content)
            return True, "OK"
        return False, "no changes"
        
    except Exception as e:
        return False, f"ERROR: {str(e)}"

def main():
    """Find and migrate all Python files in FEniCS project."""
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
    
    # Remove backup files
    python_files = [f for f in python_files if not f.endswith('.py~')]
    
    print(f"Found {len(python_files)} Python files to process\n")
    
    migrated = 0
    unchanged = 0
    errors = 0
    
    for filepath in sorted(python_files):
        changed, status = process_file(filepath)
        
        if "ERROR" in status:
            print(f"❌ {filepath}: {status}")
            errors += 1
        elif changed:
            print(f"✅ {filepath}: {status}")
            migrated += 1
        else:
            unchanged += 1
    
    print(f"\n{'='*60}")
    print(f"Summary:")
    print(f"  Migrated: {migrated} files")
    print(f"  Unchanged: {unchanged} files")
    print(f"  Errors: {errors} files")
    print(f"  Total: {len(python_files)} files")
    print(f"{'='*60}")

if __name__ == '__main__':
    main()
