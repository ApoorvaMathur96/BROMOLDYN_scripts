"""
Created on Thu Dec 17 10:42:23 2026

@author: lenovo
"""

#!/usr/bin/env python3

"""
Per-residue heavy-atom contact frequency.

Calculates the fraction of frames in which each target residue
contacts at least one residue from the other chains.

Each target residue is counted only once per frame, regardless
of the number of contacting atoms or partner residues.

Contact frequency = contacting frames / total frames

Uses MDAnalysis capped_distance for efficient contact detection.
Supports parallel processing over trajectory frames.
"""

# -----------------------------
# USER SETTINGS
# -----------------------------
TOPOLOGY = "frame500ns.pdb"
TRAJECTORY = "traj500_pbc.xtc"

CUTOFF = 4.0  # Angstrom

# Last chain is the target
TARGET_CHAIN_INDEX = -1

PARALLEL = True
N_WORKERS = 4

DISTANCE_BACKEND = "auto"

PROTEIN_SELECTION = "protein"
HEAVY_SELECTION = "not name H*"

OUT_CSV = "residue_contact_frequency.csv"

SHOW_PROGRESS = True
PROGRESS_EVERY = 100


# -----------------------------
# Imports
# -----------------------------
import os

if PARALLEL and DISTANCE_BACKEND == "auto":
    os.environ.setdefault("OMP_NUM_THREADS", "1")

from concurrent.futures import ProcessPoolExecutor, as_completed

import MDAnalysis as mda
import numpy as np
import pandas as pd

from MDAnalysis.lib.distances import capped_distance

try:
    from MDAnalysis.lib.distances import USED_OPENMP
except Exception:
    USED_OPENMP = False


# -----------------------------
# Helper functions
# -----------------------------
def choose_distance_backend(parallel):

    if DISTANCE_BACKEND != "auto":
        return DISTANCE_BACKEND

    if parallel:
        return "serial"

    return "OpenMP" if USED_OPENMP else "serial"


def capped_pairs(reference_positions, configuration_positions,
                 cutoff, box, backend):

    kwargs = dict(
        reference=reference_positions,
        configuration=configuration_positions,
        max_cutoff=cutoff,
        box=box,
        return_distances=False,
    )

    if backend not in (None, "none"):
        kwargs["backend"] = backend

    try:
        pairs = capped_distance(**kwargs)

    except TypeError:
        kwargs.pop("backend", None)
        pairs = capped_distance(**kwargs)

    except ValueError:
        kwargs["backend"] = "serial"
        pairs = capped_distance(**kwargs)

    pairs = np.asarray(pairs, dtype=np.int64)

    if pairs.size == 0:
        return np.empty((0, 2), dtype=np.int64)

    return pairs.reshape((-1, 2))


def infer_chains_from_resid_breaks(protein):

    residues = protein.residues

    if len(residues) == 0:
        raise ValueError("No protein residues found.")

    chains = []
    current_chain = [residues[0]]

    for i in range(1, len(residues)):

        prev = residues[i - 1]
        curr = residues[i]

        if curr.resid != prev.resid + 1:

            chains.append(current_chain)
            current_chain = [curr]

        else:
            current_chain.append(curr)

    chains.append(current_chain)

    return chains


def prepare_universe_and_mappings(topology, trajectory):

    u = mda.Universe(topology, trajectory)

    protein = u.select_atoms(PROTEIN_SELECTION)

    chains = infer_chains_from_resid_breaks(protein)

    target_chain_number = TARGET_CHAIN_INDEX % len(chains)

    target_residues = chains[target_chain_number]

    other_chains = [
        chain
        for idx, chain in enumerate(chains)
        if idx != target_chain_number
    ]

    other_residues = [
        res
        for chain in other_chains
        for res in chain
    ]

    n_target = len(target_residues)
    n_other = len(other_residues)

    if n_other == 0:
        raise ValueError("No other-chain residues found.")

    target_atomgroups = [
        res.atoms.select_atoms(HEAVY_SELECTION)
        for res in target_residues
    ]

    other_atomgroups = [
        res.atoms.select_atoms(HEAVY_SELECTION)
        for res in other_residues
    ]

    if any(len(ag) == 0 for ag in target_atomgroups):
        raise ValueError("Some target residues have no heavy atoms.")

    if any(len(ag) == 0 for ag in other_atomgroups):
        raise ValueError("Some other residues have no heavy atoms.")

    target_atom_indices = np.concatenate([
        ag.indices for ag in target_atomgroups
    ])

    other_atom_indices = np.concatenate([
        ag.indices for ag in other_atomgroups
    ])

    target_heavy = u.atoms[target_atom_indices]
    other_heavy = u.atoms[other_atom_indices]

    # Map each target heavy atom to its residue index
    target_atom_to_res = np.concatenate([
        np.full(len(ag), i, dtype=np.int32)
        for i, ag in enumerate(target_atomgroups)
    ])

    row_labels = [
        f"Chain{target_chain_number}:{res.resid}"
        for res in target_residues
    ]

    metadata = {
        "n_chains": len(chains),
        "n_target": n_target,
        "n_other": n_other,
        "row_labels": row_labels,
        "target_chain_number": target_chain_number,
    }

    return (
        u,
        target_heavy,
        other_heavy,
        target_atom_to_res,
        metadata,
    )


# -----------------------------
# Contact counting
# -----------------------------
def count_contacts_in_current_universe(
    u,
    target_heavy,
    other_heavy,
    target_atom_to_res,
    n_target,
    frame_start,
    frame_stop,
    backend,
):

    # One count per target residue per contacting frame
    residue_counts = np.zeros(n_target, dtype=np.int64)

    n_frames = 0

    for local_i, ts in enumerate(
        u.trajectory[frame_start:frame_stop]
    ):

        pairs = capped_pairs(
            target_heavy.positions,
            other_heavy.positions,
            cutoff=CUTOFF,
            box=ts.dimensions,
            backend=backend,
        )

        if len(pairs) > 0:

            # Identify target residues involved in atom contacts
            target_res_i = target_atom_to_res[pairs[:, 0]]

            # Each target residue counted only once per frame
            contacted_residues = np.unique(target_res_i)

            residue_counts[contacted_residues] += 1

        n_frames += 1

        if SHOW_PROGRESS and frame_start == 0 and not PARALLEL:

            iframe = frame_start + local_i + 1

            if iframe % PROGRESS_EVERY == 0:
                print(f"Processed {iframe} frames")

    return residue_counts, n_frames


# -----------------------------
# Parallel worker
# -----------------------------
def worker_count_contacts(args):

    topology, trajectory, frame_start, frame_stop, backend = args

    (
        u,
        target_heavy,
        other_heavy,
        target_atom_to_res,
        metadata,
    ) = prepare_universe_and_mappings(topology, trajectory)

    counts, n_frames = count_contacts_in_current_universe(
        u=u,
        target_heavy=target_heavy,
        other_heavy=other_heavy,
        target_atom_to_res=target_atom_to_res,
        n_target=metadata["n_target"],
        frame_start=frame_start,
        frame_stop=frame_stop,
        backend=backend,
    )

    return counts, n_frames


def split_frame_ranges(n_frames, n_workers):

    if n_frames <= 0:
        return []

    n_workers = min(max(1, n_workers), n_frames)

    edges = np.linspace(
        0, n_frames, n_workers + 1, dtype=int
    )

    ranges = []

    for i in range(n_workers):

        start = int(edges[i])
        stop = int(edges[i + 1])

        if start < stop:
            ranges.append((start, stop))

    return ranges


# -----------------------------
# Serial execution
# -----------------------------
def run_serial():

    backend = choose_distance_backend(parallel=False)

    (
        u,
        target_heavy,
        other_heavy,
        target_atom_to_res,
        metadata,
    ) = prepare_universe_and_mappings(TOPOLOGY, TRAJECTORY)

    n_total_frames = len(u.trajectory)

    print(f"chains: {metadata['n_chains']}")
    print(f"target residues: {metadata['n_target']}")
    print(f"other residues: {metadata['n_other']}")
    print(f"frames: {n_total_frames}")
    print(f"distance backend: {backend}")
    print("mode: serial")

    counts, n_frames = count_contacts_in_current_universe(
        u=u,
        target_heavy=target_heavy,
        other_heavy=other_heavy,
        target_atom_to_res=target_atom_to_res,
        n_target=metadata["n_target"],
        frame_start=0,
        frame_stop=n_total_frames,
        backend=backend,
    )

    return counts, n_frames, metadata


# -----------------------------
# Parallel execution
# -----------------------------
def run_parallel():

    backend = choose_distance_backend(parallel=True)

    (
        u,
        _,
        _,
        _,
        metadata,
    ) = prepare_universe_and_mappings(TOPOLOGY, TRAJECTORY)

    n_total_frames = len(u.trajectory)

    frame_ranges = split_frame_ranges(
        n_total_frames, N_WORKERS
    )

    print(f"chains: {metadata['n_chains']}")
    print(f"target residues: {metadata['n_target']}")
    print(f"other residues: {metadata['n_other']}")
    print(f"frames: {n_total_frames}")
    print(f"distance backend per worker: {backend}")
    print(f"mode: multiprocessing with {len(frame_ranges)} workers")

    if n_total_frames == 0:
        raise RuntimeError("Trajectory contains no frames.")

    args = [
        (TOPOLOGY, TRAJECTORY, start, stop, backend)
        for start, stop in frame_ranges
    ]

    total_counts = np.zeros(
        metadata["n_target"],
        dtype=np.int64,
    )

    total_frames = 0

    with ProcessPoolExecutor(
        max_workers=len(frame_ranges)
    ) as executor:

        futures = [
            executor.submit(worker_count_contacts, arg)
            for arg in args
        ]

        for future in as_completed(futures):

            partial_counts, partial_frames = future.result()

            total_counts += partial_counts
            total_frames += partial_frames

            print(
                f"finished worker chunk: {partial_frames} frames"
            )

    return total_counts, total_frames, metadata


# -----------------------------
# Main
# -----------------------------
def main():

    if PARALLEL:
        counts, n_frames, metadata = run_parallel()
    else:
        counts, n_frames, metadata = run_serial()

    if n_frames == 0:
        raise RuntimeError("No frames were processed.")

    # Fraction of frames with at least one contact
    contact_frequency_per_residue = counts / n_frames

    df = pd.DataFrame({
        "Residue": metadata["row_labels"],
        "Contact_Frequency": contact_frequency_per_residue,
    })

    df.to_csv(OUT_CSV, index=False)

    print(f"processed frames: {n_frames}")
    print(
        f"contact frequency shape: "
        f"{contact_frequency_per_residue.shape}"
    )
    print(f"wrote {OUT_CSV}")


if __name__ == "__main__":
    main()