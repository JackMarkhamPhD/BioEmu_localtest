#!/usr/bin/env python3
"""Benchmark BioEmu sampling time vs sequence length.
Runs increasing sequence lengths until time-per-structure > 5 min."""
import time
import sys
import os
import subprocess
import tempfile
import glob

BASE_SEQ = "GYDPETGTWG"  # 10-residue Chignolin
LENGTHS = [50, 100, 200, 300, 400, 500, 600, 800]
NUM_SAMPLES = 10
TIMEOUT_PER_STRUCTURE = 300  # 5 min

results = []

# Use the activated environment's python
python = sys.executable

try:
    import mdtraj
except ImportError:
    subprocess.check_call([python, '-m', 'pip', 'install', 'mdtraj'])

import mdtraj as md

for L in LENGTHS:
    repeats = (L // len(BASE_SEQ)) + 1
    seq = (BASE_SEQ * repeats)[:L]

    print(f"\n{'='*60}")
    print(f"  Sequence length: {L} residues")
    print(f"  Sequence: {seq[:20]}...{seq[-20:]}")
    print(f"{'='*60}")

    outdir = tempfile.mkdtemp(suffix=f'_len{L}')

    start = time.time()
    try:
        proc = subprocess.run(
            [python, '-m', 'bioemu.sample', seq, str(NUM_SAMPLES), outdir,
             '--filter_samples', 'False'],
            capture_output=True, text=True,
            timeout=TIMEOUT_PER_STRUCTURE * NUM_SAMPLES * 3,
        )
        elapsed = time.time() - start
        per_struct = elapsed / NUM_SAMPLES

        # Check for errors
        if proc.returncode != 0:
            # Check if it's a memory issue
            stderr_tail = proc.stderr[-5000:].lower()
            if 'cuda' in stderr_tail and ('memory' in stderr_tail or 'out of memory' in stderr_tail):
                print(f"  CUDA OOM — likely at length {L}")
                results.append((L, elapsed, per_struct, 0, 'OOM'))
                break
            else:
                print(f"  ERROR (rc={proc.returncode}): {proc.stderr[-300:]}")
                results.append((L, elapsed, per_struct, 0, f'ERROR {proc.returncode}'))
                # Continue to next length
                continue

        # Count output frames
        xtc = os.path.join(outdir, 'samples.xtc')
        pdb = os.path.join(outdir, 'topology.pdb')
        if os.path.exists(xtc) and os.path.exists(pdb):
            try:
                traj = md.load(xtc, top=pdb)
                n_frames = traj.n_frames
            except Exception as e:
                print(f"  Load error: {e}")
                n_frames = 0
        else:
            n_frames = 0

        print(f"  Time: {elapsed:.1f}s total, {per_struct:.1f}s per structure")
        print(f"  Output: {n_frames} frames")

        results.append((L, elapsed, per_struct, n_frames, 'OK'))

        if per_struct > TIMEOUT_PER_STRUCTURE:
            print(f"  >>> Exceeded {TIMEOUT_PER_STRUCTURE}s/struct limit — stopping")
            break

    except subprocess.TimeoutExpired:
        elapsed = time.time() - start
        per_struct = elapsed / NUM_SAMPLES
        print(f"  TIMEOUT after {elapsed:.0f}s ({per_struct:.1f}s/struct)")
        results.append((L, elapsed, per_struct, 0, 'TIMEOUT'))
        break
    except Exception as e:
        elapsed = time.time() - start
        per_struct = elapsed / NUM_SAMPLES
        print(f"  EXCEPTION: {e}")
        results.append((L, elapsed, per_struct, 0, str(e)[:60]))
        if 'memory' in str(e).lower():
            break

# Summary
print("\n\n")
print("=" * 70)
print(f"{'BioEmu Sequence Length Benchmark':^70}")
print(f"{'GPU: NVIDIA TITAN Xp (12 GB), Python 3.12, torch 2.6.0+cu118':^70}")
print("=" * 70)
print(f"{'Length':>8} {'Total(s)':>10} {'s/struct':>10} {'Frames':>8} {'Note':>20}")
print("-" * 70)
for L, total, per, frames, note in results:
    print(f"{L:>8} {total:>10.1f} {per:>10.1f} {frames:>8} {note:>20}")
print("=" * 70)