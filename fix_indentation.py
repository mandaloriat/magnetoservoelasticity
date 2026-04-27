#!/usr/bin/env python3
"""Fix indentation issues (tabs vs spaces)."""

import os
import glob
from pathlib import Path

def fix_indentation(filepath):
    """Convert tabs to spaces (4 spaces per tab)."""
    try:
        with open(filepath, 'rb') as f:
            content_bytes = f.read()
        
        # Remove null bytes if present
        content_bytes = content_bytes.replace(b'\x00', b'')
        
        # Decode to string
        content = content_bytes.decode('utf-8', errors='ignore')
        
        # Replace tabs with 4 spaces
        fixed_content = content.replace('\t', '    ')
        
        # Write back
        with open(filepath, 'w', encoding='utf-8') as f:
            f.write(fixed_content)
        
        return True, "Fixed"
    except Exception as e:
        return False, str(e)

def main():
    """Fix all files with indentation issues."""
    problem_files = [
        'FEniCS/magnetic_potential/extra_domain2d/shellboundary2d.py',
        'FEniCS/permanent_magnets/shell_and_bias/mpi/BIN/postproc.py',
        'FEniCS/permanent_magnets/shell_and_bias/mpi/BIN/proc.py',
        'FEniCS/permanent_magnets/shell_and_bias/mpi/BIN/proc2.py',
        'FEniCS/supermodel/actuator/bin/functions.py',
        'FEniCS/supermodel/actuator/bin/proc.py',
        'FEniCS/supermodel/actuator/bin/proc2.py',
        'FEniCS/supermodel/actuator/launch.py',
        'FEniCS/supermodel/actuator/launch2.py',
    ]
    
    for filepath in problem_files:
        # Convert to backslash path for Windows
        filepath = filepath.replace('/', '\\')
        if os.path.exists(filepath):
            fixed, status = fix_indentation(filepath)
            if fixed:
                print(f"✅ {filepath}: {status}")
            else:
                print(f"❌ {filepath}: {status}")
        else:
            # Try forward slashes
            filepath_fwd = filepath.replace('\\', '/')
            if os.path.exists(filepath_fwd):
                fixed, status = fix_indentation(filepath_fwd)
                if fixed:
                    print(f"✅ {filepath_fwd}: {status}")
                else:
                    print(f"❌ {filepath_fwd}: {status}")

if __name__ == '__main__':
    main()
