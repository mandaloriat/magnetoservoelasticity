#!/usr/bin/env python3
"""
Fix remaining Python 3 migration issues from previous script.
Handles mixed-up print statements like: print("text"), var -> print("text", var)
"""

import os
import re
import glob
from pathlib import Path

def fix_broken_print_statements(content):
    """Fix print statements where parenthesis ended too early."""
    # Fix pattern: print("..."), something -> print("...", something)
    # This regex finds print("..."), followed by something on the same line
    pattern = r'print\((["\'].*?["\'])\),\s*(.+?)(?=\n|$)'
    
    def replacer(match):
        quote_str = match.group(1)
        rest = match.group(2)
        return f'print({quote_str}, {rest})'
    
    content = re.sub(pattern, replacer, content, flags=re.MULTILINE)
    
    # Also fix: print("text") ,var -> print("text", var)
    pattern2 = r'print\(([^)]+)\)\s*,\s*(.+?)(?=\n|$)'
    content = re.sub(pattern2, r'print(\1, \2)', content, flags=re.MULTILINE)
    
    return content

def process_file(filepath):
    """Process a single Python file for cleanup."""
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            original_content = f.read()
        
        content = original_content
        content = fix_broken_print_statements(content)
        
        # Write back if changed
        if content != original_content:
            with open(filepath, 'w', encoding='utf-8') as f:
                f.write(content)
            return True
        return False
        
    except Exception as e:
        print(f"ERROR in {filepath}: {e}")
        return False

def main():
    """Find and fix all Python files."""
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
    
    print(f"Checking {len(python_files)} Python files for print statement issues\n")
    
    fixed = 0
    for filepath in sorted(python_files):
        if process_file(filepath):
            print(f"✅ Fixed: {filepath}")
            fixed += 1
    
    print(f"\nFixed {fixed} files")

if __name__ == '__main__':
    main()
