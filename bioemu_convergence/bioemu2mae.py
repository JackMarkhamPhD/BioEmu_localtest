#!/usr/bin/env python3
"""
bioemu2mae — Convert BioEmu output trajectories to Maestro .mae format.

Converts BioEmu-format trajectories (XTC + PDB topology, or PDB directory)
into multi-structure Maestro .mae files readable by Schrödinger Maestro.

Requires:
  - BioEmu environment with mdtraj (for loading trajectories)
  - Schrödinger installation at $SCHRODINGER (for structconvert)

Usage:
  # From XTC + topology
  python bioemu2mae.py --traj samples.xtc --top topology.pdb -o ensemble.mae

  # From directory of PDB files
  python bioemu2mae.py --pdb-dir ./frames/ -o ensemble.mae

  # Specify a custom Schrödinger installation
  python bioemu2mae.py --traj samples.xtc --top top.pdb \
    -o ensemble.mae --schrodinger /opt/schrodinger2025-3
"""

import argparse
import os
import subprocess
import sys
import tempfile


def find_schrodinger():
    """Locate Schrödinger installation."""
    env = os.environ.get('SCHRODINGER')
    if env and os.path.isdir(env):
        return env
    for d in ['/opt/schrodinger2025-3', '/opt/schrodinger2023-2',
              '/opt/schrodinger', '/usr/local/schrodinger']:
        if os.path.isdir(d):
            return d
    return None


def check_dep(cmd, name):
    """Check if a shell command is available."""
    try:
        subprocess.run(cmd, shell=True, capture_output=True, timeout=10)
        return True
    except Exception:
        return False


def run_mdtraj_convert(traj, top, out_pdb):
    """Use mdtraj to convert XTC+PDB to multi-model PDB (subprocess in venv)."""
    python_bin = sys.executable
    code = (
        f"import mdtraj as md\n"
        f"traj = md.load('{traj}', top='{top}')\n"
        f"traj.save('{out_pdb}')\n"
        f"print(f'Written {{traj.n_frames}} frames, {{traj.n_atoms}} atoms, "
        f"{{traj.topology.n_residues}} residues to {out_pdb}')\n"
    )
    result = subprocess.run(
        [python_bin, '-c', code],
        capture_output=True, text=True, timeout=600,
    )
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        raise RuntimeError('mdtraj conversion failed')
    print(result.stdout.strip())
    return result.stdout.strip()


def run_pdb_to_mae(pdb_file, mae_file, schrod):
    """Use Schrödinger structconvert to convert multi-model PDB -> MAE."""
    structconvert = os.path.join(schrod, 'utilities', 'structconvert')
    run_wrapper = os.path.join(schrod, 'run')
    cmd = [run_wrapper, structconvert, pdb_file, mae_file]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        raise RuntimeError('structconvert failed')
    print(result.stdout.strip())


def load_pdb_dir(pdb_dir, out_pdb):
    """Load all PDBs from a directory into a single multi-model PDB via mdtraj."""
    import glob
    python_bin = sys.executable
    pdbs = sorted(glob.glob(os.path.join(pdb_dir, '*.pdb')))
    if not pdbs:
        raise FileNotFoundError(f'No .pdb files found in {pdb_dir}')
    pdbs_str = '[' + ','.join(f"'{p}'" for p in pdbs) + ']'
    code = (
        f"import mdtraj as md\n"
        f"structures = [md.load(p) for p in {pdbs_str}]\n"
        f"traj = md.join(structures)\n"
        f"traj.save('{out_pdb}')\n"
        f"print(f'Loaded {{len(structures)}} files: {{traj.n_frames}} frames, "
        f"{{traj.n_atoms}} atoms, {{traj.topology.n_residues}} residues')\n"
    )
    result = subprocess.run(
        [python_bin, '-c', code],
        capture_output=True, text=True, timeout=600,
    )
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        raise RuntimeError('mdtraj PDB loading failed')
    print(result.stdout.strip())


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description='Convert BioEmu trajectories to Maestro .mae format')
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--traj', help='Trajectory file (.xtc, .dcd, .h5)')
    group.add_argument('--pdb-dir', help='Directory of individual .pdb files')
    parser.add_argument('--top', help='Topology (.pdb/.gro) — required with --traj')
    parser.add_argument('-o', '--output', default='output.mae',
                        help='Output .mae filename (default: output.mae)')
    parser.add_argument('--schrodinger', help='Path to Schrödinger installation '
                        '(default: auto-detect from $SCHRODINGER or /opt)')
    parser.add_argument('--keep-pdb', action='store_true',
                        help='Keep the intermediate multi-model PDB file')
    return parser.parse_args(argv)


def main():
    args = parse_args()

    # Locate Schrödinger
    schrod = args.schrodinger or find_schrodinger()
    if not schrod:
        print('ERROR: Could not find Schrödinger installation. '
              'Set $SCHRODINGER or pass --schrodinger.', file=sys.stderr)
        sys.exit(1)
    structconvert = os.path.join(schrod, 'utilities', 'structconvert')
    if not os.path.isfile(structconvert):
        print(f'ERROR: structconvert not found at {structconvert}', file=sys.stderr)
        sys.exit(1)
    print(f'Schrödinger installation: {schrod}')

    # Check mdtraj availability in current python
    try:
        import mdtraj
    except ImportError:
        print('ERROR: mdtraj not available. Activate the bioemu-env:\n'
              '  source /home/jack/bioemu-env/bin/activate', file=sys.stderr)
        sys.exit(1)

    with tempfile.TemporaryDirectory() as tmpdir:
        inter_pdb = os.path.join(tmpdir, 'intermediate.pdb')

        # Step 1: load trajectory, write multi-model PDB
        if args.traj:
            if not args.top:
                print('ERROR: --top is required with --traj', file=sys.stderr)
                sys.exit(1)
            print(f'Loading trajectory: {args.traj}')
            print(f'Topology: {args.top}')
            run_mdtraj_convert(args.traj, args.top, inter_pdb)
        elif args.pdb_dir:
            print(f'Loading PDBs from: {args.pdb_dir}')
            load_pdb_dir(args.pdb_dir, inter_pdb)

        # Step 2: convert multi-model PDB to MAE via Schrödinger
        print(f'\nConverting to Maestro format: {args.output}')
        run_pdb_to_mae(inter_pdb, args.output, schrod)

        # Optional: keep PDB
        if args.keep_pdb:
            import shutil
            pdb_out = args.output.rsplit('.', 1)[0] + '.pdb'
            shutil.copy2(inter_pdb, pdb_out)
            print(f'Intermediate PDB kept: {pdb_out}')

    # Verify output
    out_size = os.path.getsize(args.output)
    verify_code = (
        "from schrodinger.structure import StructureReader; "
        f"r = StructureReader('{args.output}'); "
        "count = sum(1 for _ in r); r.close(); "
        "print(f'{count} structures in MAE')"
    )
    result = subprocess.run(
        [os.path.join(schrod, 'run'), 'python3', '-c', verify_code],
        capture_output=True, text=True, timeout=30,
    )
    # Filter out schrodinger warnings (lines starting with WARNING)
    for line in result.stdout.splitlines():
        if not line.startswith('WARNING') and 'structures' in line:
            print('Verified: ' + line.strip())
    print(f'File size: {out_size / 1024:.1f} KB')


if __name__ == '__main__':
    main()