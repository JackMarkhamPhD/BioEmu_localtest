#!/usr/bin/env python3
"""Convert BioEmu XTC+PDB to Schrodinger .trj trajectory format.

Usage: python3 xtc2trj_schro.py samples.xtc topology.pdb output.trj
"""
import sys
import mdtraj as md

xtc = sys.argv[1]
pdb = sys.argv[2]
out = sys.argv[3]

traj = md.load(xtc, top=pdb)

with open(out, 'w') as f:
    for frame_idx in range(traj.n_frames):
        xyz = traj.xyz[frame_idx] * 10  # nm -> Angstroms
        f.write('TITLE\n')
        f.write(f'Frame {frame_idx + 1}\n')
        for i in range(traj.n_atoms):
            f.write('{:12.6f} {:12.6f} {:12.6f}\n'.format(xyz[i, 0], xyz[i, 1], xyz[i, 2]))
        f.write('END\n')
        f.write('\n')

print(f'Wrote {traj.n_frames} frames ({traj.n_atoms} atoms) to {out}')