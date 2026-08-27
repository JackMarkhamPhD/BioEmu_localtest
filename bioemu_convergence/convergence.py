#!/usr/bin/env python3
"""
Convergence analysis for BioEmu structural ensembles.

Determines how many independent equilibrium samples are needed for
typical molecular properties (Rg, per-residue RMSF, contact probability)
to converge within user-defined tolerances.

Usage:
    python convergence.py --traj samples.xtc --top topology.pdb --sequence GYDPETGTWG
    python convergence.py --pdb_dir ./pdbs/ --sequence MKTA...
"""

import argparse
import sys
import os
import warnings

import mdtraj as md
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore', category=UserWarning, module='mdtraj')

# ---------------------------------------------------------------------------
# Convergence thresholds (can be overridden via CLI)
# ---------------------------------------------------------------------------
DEFAULT_RG_THRESHOLD = 0.5       # Å
DEFAULT_RMSF_THRESHOLD = 0.3     # Å
DEFAULT_CONTACT_THRESHOLD = 0.03 # fraction

# ---------------------------------------------------------------------------
# Bootstrap helpers (use global numpy RNG for reproducibility)
# ---------------------------------------------------------------------------

def bootstrap_ci_at_N(values, N, n_resample, ci=95):
    """Resample N items from `values` (no replacement), compute mean. Repeat."""
    means = np.array([
        np.random.choice(values, size=N, replace=False).mean()
        for _ in range(n_resample)
    ])
    low = np.percentile(means, (100 - ci) / 2)
    high = np.percentile(means, 100 - (100 - ci) / 2)
    return float(means.mean()), float(low), float(high)


# ---------------------------------------------------------------------------
# Property calculators
# ---------------------------------------------------------------------------

def compute_rg(traj):
    """Radius of gyration (Å) for each frame."""
    return md.compute_rg(traj)  # already in Å


def compute_rmsf(traj):
    """Per-residue Cα RMSF over all frames. Aligns all frames to first.
    Returns per-frame mean backbone displacement for bootstrap analysis,
    and per-residue RMSF array.
    """
    # Select C-alpha atoms
    ca = traj.topology.select('name CA')
    if len(ca) == 0:
        ca = np.array([a.index for a in traj.topology.atoms
                       if a.name.upper() in ('CA', 'C3\'', 'C5\'')])
    if len(ca) == 0:
        bb = traj.topology.select('backbone')
        ca = bb if len(bb) > 0 else np.arange(traj.n_atoms)

    # Align to first frame on CA
    traj_aligned = traj.superpose(traj, frame=0, atom_indices=ca)

    # Per-residue RMSF on CA atoms
    ca_traj = traj_aligned.atom_slice(ca)
    per_res_rmsf = np.sqrt(((ca_traj.xyz - ca_traj.xyz.mean(axis=0)) ** 2).mean(axis=(0, 2)))

    # Per-frame mean backbone displacement from mean structure (for bootstrap)
    mean_coords = ca_traj.xyz.mean(axis=0)
    frame_disp = np.sqrt(
        ((ca_traj.xyz - mean_coords[None, :, :]) ** 2).mean(axis=(1, 2))
    )

    return frame_disp, per_res_rmsf


def compute_contact_probs(traj, distance_cutoff=8.0, n_pairs=100):
    """Contact probability for selected residue pairs.
    Returns dict mapping (res_i, res_j) -> array of contact indicators (0/1).
    """
    topology = traj.topology

    # Select CB (or CA for GLY) for each residue
    sel_indices = []
    res_indices = []
    for res in topology.residues:
        if res.name == 'GLY':
            atom = next((a for a in res.atoms if a.name == 'CA'), None)
        else:
            atom = next((a for a in res.atoms if a.name == 'CB'), None)
        if atom is None:
            atom = next(res.atoms)
        sel_indices.append(atom.index)
        res_indices.append(res.index)

    sel_indices = np.array(sel_indices)
    n_res = len(sel_indices)

    # Generate stratified candidate pairs (i < j, sequence separation >= 2)
    all_pairs = [(i, j) for i in range(n_res) for j in range(i + 2, n_res)]

    short_r = [(i, j) for i, j in all_pairs if j - i <= 5]
    medium_r = [(i, j) for i, j in all_pairs if 6 <= j - i <= 20]
    long_r = [(i, j) for i, j in all_pairs if j - i > 20]

    selected = []
    n_long = max(1, n_pairs // 2)
    n_med = max(1, n_pairs // 3)
    n_short = n_pairs - n_long - n_med

    for pool, n in [(long_r, n_long), (medium_r, n_med), (short_r, n_short)]:
        if not pool:
            continue
        k = min(n, len(pool))
        selected.extend(pool[i] for i in np.random.choice(len(pool), size=k, replace=False))

    # Compute per-frame contact status for each pair
    pair_contacts = {}
    for i, j in selected:
        ai = sel_indices[i]
        aj = sel_indices[j]
        dists = np.linalg.norm(traj.xyz[:, ai, :] - traj.xyz[:, aj, :], axis=1) * 10
        pair_contacts[(i, j)] = (dists < distance_cutoff).astype(float)

    return pair_contacts


# ---------------------------------------------------------------------------
# Convergence detection
# ---------------------------------------------------------------------------

def find_convergence(N_list, means, cis, threshold):
    """Find smallest N where CI width < threshold AND mean change < threshold."""
    widths = [h - l for _, l, h in cis]

    for idx in range(len(N_list)):
        if widths[idx] < threshold:
            if idx + 1 < len(N_list):
                mean_change = abs(means[idx + 1] - means[idx])
                if mean_change < threshold:
                    return N_list[idx], means[idx]
            else:
                return N_list[idx], means[idx]

    return N_list[-1], means[-1]


# ---------------------------------------------------------------------------
# Main convergence pipeline
# ---------------------------------------------------------------------------

def run_convergence(traj, sequence='', n_bootstrap=100,
                    rg_threshold=DEFAULT_RG_THRESHOLD,
                    rmsf_threshold=DEFAULT_RMSF_THRESHOLD,
                    contact_threshold=DEFAULT_CONTACT_THRESHOLD,
                    ci_level=95):
    """Run full convergence analysis on a trajectory."""

    n_total = traj.n_frames
    if n_total < 10:
        raise ValueError(f'Need at least 10 frames, got {n_total}')

    # Sample sizes to test
    sample_sizes = [10, 25, 50, 100, 200, 500, 1000, 2000, 5000, 10000]
    sample_sizes = [n for n in sample_sizes if n <= n_total]
    if sample_sizes[-1] < n_total:
        sample_sizes.append(n_total)

    print(f'Total frames: {n_total}')
    print(f'Sample sizes to test: {sample_sizes}')
    print()

    results = {}

    # -------------------------------------------------------------------
    # 1. Radius of gyration
    # -------------------------------------------------------------------
    print('Computing radius of gyration...')
    rg_all = compute_rg(traj)

    rg_means = []
    rg_cis = []
    for N in sample_sizes:
        m, lo, hi = bootstrap_ci_at_N(rg_all, N, n_bootstrap, ci_level)
        rg_means.append(m)
        rg_cis.append((m, lo, hi))

    rg_converged_N, rg_converged_val = find_convergence(
        sample_sizes, rg_means, rg_cis, rg_threshold)
    results['Rg'] = {
        'sample_sizes': sample_sizes,
        'means': rg_means,
        'cis': rg_cis,
        'converged_N': rg_converged_N,
        'converged_value': rg_converged_val,
        'threshold': rg_threshold,
        'unit': 'Å',
    }
    print(f'  Rg converges at N={rg_converged_N} (value={rg_converged_val:.2f} Å)')
    print()

    # -------------------------------------------------------------------
    # 2. Per-residue / backbone RMSF
    # -------------------------------------------------------------------
    print('Computing per-residue RMSF...')
    frame_disp, per_res_rmsf = compute_rmsf(traj)

    rmsf_means = []
    rmsf_cis = []
    for N in sample_sizes:
        m, lo, hi = bootstrap_ci_at_N(frame_disp, N, n_bootstrap, ci_level)
        rmsf_means.append(m)
        rmsf_cis.append((m, lo, hi))

    rmsf_converged_N, rmsf_converged_val = find_convergence(
        sample_sizes, rmsf_means, rmsf_cis, rmsf_threshold)
    results['RMSF'] = {
        'sample_sizes': sample_sizes,
        'means': rmsf_means,
        'cis': rmsf_cis,
        'converged_N': rmsf_converged_N,
        'converged_value': rmsf_converged_val,
        'threshold': rmsf_threshold,
        'unit': 'Å',
        'per_residue': per_res_rmsf,
    }
    print(f'  RMSF converges at N={rmsf_converged_N} (value={rmsf_converged_val:.2f} Å)')
    print()

    # -------------------------------------------------------------------
    # 3. Contact probability
    # -------------------------------------------------------------------
    print('Computing contact probabilities...')
    pair_contacts = compute_contact_probs(traj, n_pairs=100)
    pair_keys = list(pair_contacts.keys())
    print(f'  Tracking {len(pair_keys)} residue pairs...')

    # At each N, compute mean contact probability across all pairs
    contact_overall_means = []
    contact_overall_cis = []

    for n_idx, N in enumerate(sample_sizes):
        vals_at_N = []
        for contacts in pair_contacts.values():
            m, lo, hi = bootstrap_ci_at_N(contacts, N, max(30, n_bootstrap // 2), ci_level)
            vals_at_N.append(m)
        vals_at_N = np.array(vals_at_N)
        m_all = float(vals_at_N.mean())
        lo_all = float(np.percentile(vals_at_N, (100 - ci_level) / 2))
        hi_all = float(np.percentile(vals_at_N, 100 - (100 - ci_level) / 2))
        contact_overall_means.append(m_all)
        contact_overall_cis.append((m_all, lo_all, hi_all))

    contact_converged_N, contact_converged_val = find_convergence(
        sample_sizes, contact_overall_means, contact_overall_cis,
        contact_threshold)

    results['Contact probability'] = {
        'sample_sizes': sample_sizes,
        'means': contact_overall_means,
        'cis': contact_overall_cis,
        'converged_N': contact_converged_N,
        'converged_value': contact_converged_val,
        'threshold': contact_threshold,
        'unit': 'fraction',
    }
    print(f'  Contact probability converges at N={contact_converged_N} '
          f'(mean fraction={contact_converged_val:.3f})')
    print()

    return results, sample_sizes


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def make_plot(results, sample_sizes, sequence, output='convergence_report.png'):
    """Create multi-panel convergence plot."""
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    colors = ['#2E86AB', '#A23B72', '#F18F01']

    for ax, (prop_name, data), color in zip(axes, results.items(), colors):
        Ns = data['sample_sizes']
        means = data['means']
        cis = data['cis']
        conv_N = data['converged_N']
        conv_val = data['converged_value']
        threshold = data['threshold']

        lows = [c[1] for c in cis]
        highs = [c[2] for c in cis]

        # Shaded CI band
        ax.fill_between(Ns, lows, highs, alpha=0.25, color=color)
        # Mean line
        ax.plot(Ns, means, '-o', color=color, markersize=5, linewidth=2, label='Mean')

        # Converged value horizontal line
        ax.axhline(conv_val, color='green', linestyle='--', linewidth=1.5,
                   label=f'Converged: {conv_val:.2f} {data["unit"]}')

        # Minimum N vertical dashed line
        ax.axvline(conv_N, color='red', linestyle=':', linewidth=1.5,
                   label=f'Min N = {conv_N}')

        ax.set_xlabel('Number of samples')
        ax.set_ylabel(f'{prop_name} ({data["unit"]})')
        ax.set_title(f'{prop_name} convergence\n(threshold \u00b1{threshold} {data["unit"]})')
        ax.legend(fontsize=7, loc='upper right')
        ax.set_xscale('log')
        ax.set_xlim(left=max(5, min(Ns) * 0.8))
        ax.set_xticks(Ns)
        ax.set_xticklabels([str(n) for n in Ns], rotation=45, fontsize=7)

    fig.suptitle(f'Convergence Analysis{f" — {sequence}" if sequence else ""}',
                 fontsize=14, y=1.02)
    plt.tight_layout()
    fig.savefig(output, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'Plot saved to {output}')


# ---------------------------------------------------------------------------
# Summary table
# ---------------------------------------------------------------------------

def print_summary(results):
    """Print final convergence summary table."""
    print()
    print('=' * 65)
    print(f'{"Property":<25} {"Converged value":>18} {"Min samples":>12}')
    print('-' * 65)
    for prop_name, data in results.items():
        val = data['converged_value']
        unit = data['unit']
        N = data['converged_N']
        val_str = f'{val:.3f} {unit}' if unit == 'fraction' else f'{val:.2f} {unit}'
        print(f'{prop_name:<25} {val_str:>18} {N:>12}')
    print('=' * 65)
    print()


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description='Convergence analysis for BioEmu structural ensembles')
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--traj', help='Trajectory file (.xtc, .dcd, .h5)')
    input_group.add_argument('--pdb-dir', help='Directory of .pdb files')
    parser.add_argument('--top', help='Topology file (.pdb, .gro) — needed with --traj')
    parser.add_argument('--sequence', default='', help='Protein sequence for labelling')
    parser.add_argument('--bootstrap', type=int, default=100,
                        help='Number of bootstrap resamples (default: 100)')
    parser.add_argument('--rg-threshold', type=float, default=DEFAULT_RG_THRESHOLD,
                        help=f'Rg convergence threshold in Å (default: {DEFAULT_RG_THRESHOLD})')
    parser.add_argument('--rmsf-threshold', type=float, default=DEFAULT_RMSF_THRESHOLD,
                        help=f'RMSF convergence threshold in Å (default: {DEFAULT_RMSF_THRESHOLD})')
    parser.add_argument('--contact-threshold', type=float, default=DEFAULT_CONTACT_THRESHOLD,
                        help=f'Contact probability threshold (default: {DEFAULT_CONTACT_THRESHOLD})')
    parser.add_argument('--seed', type=int, default=None,
                        help='Random seed for bootstrap reproducibility')
    parser.add_argument('--output', default='convergence_report.png',
                        help='Output plot filename (default: convergence_report.png)')
    return parser.parse_args(argv)


def main():
    args = parse_args()

    if args.seed is not None:
        np.random.seed(args.seed)
        print(f'Random seed: {args.seed}')

    # Load trajectory
    if args.traj:
        if not args.top:
            print('ERROR: --top is required with --traj', file=sys.stderr)
            sys.exit(1)
        print(f'Loading trajectory: {args.traj}')
        print(f'Topology: {args.top}')
        traj = md.load(args.traj, top=args.top)
    elif args.pdb_dir:
        pdbs = sorted([os.path.join(args.pdb_dir, f) for f in os.listdir(args.pdb_dir)
                       if f.endswith('.pdb') or f.endswith('.pdb.gz')])
        if not pdbs:
            print(f'ERROR: No .pdb files found in {args.pdb_dir}', file=sys.stderr)
            sys.exit(1)
        print(f'Loading {len(pdbs)} PDB files from {args.pdb_dir}')
        structures = [md.load(pdb) for pdb in pdbs]
        traj = md.join(structures)
        print(f'  → {traj.n_frames} frames loaded')

    print(f'  {traj.n_frames} frames, {traj.n_atoms} atoms, '
          f'{traj.topology.n_residues} residues')
    print()

    if args.sequence:
        print(f'Sequence: {args.sequence}')
        print()

    # Run analysis
    results, sample_sizes = run_convergence(
        traj,
        sequence=args.sequence,
        n_bootstrap=args.bootstrap,
        rg_threshold=args.rg_threshold,
        rmsf_threshold=args.rmsf_threshold,
        contact_threshold=args.contact_threshold,
    )

    # Print summary
    print_summary(results)

    # Make plot
    make_plot(results, sample_sizes, args.sequence, args.output)


if __name__ == '__main__':
    main()