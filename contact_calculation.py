import numpy as np
import pandas as pd
from MDAnalysis import Universe
from MDAnalysis.topology.guessers import guess_atom_element
from MDAnalysis.lib.distances import distance_array
from multiprocessing import Pool, cpu_count
import os
import argparse
import re


# Argument parsing
parser = argparse.ArgumentParser(description="MDAnalysis parallel processing script.")
parser.add_argument("-top", "--topology", required=True, help="Topology file (e.g., PDB)")
parser.add_argument("-traj", "--trajectory", required=True, help="Trajectory file (e.g., XTC)")
parser.add_argument("-num", "--traj_number", required=True, help=" traj_sim_NUMBER(1-52)")
args = parser.parse_args()

num = args.traj_number
topology = args.topology
trajectory = args.trajectory

# File paths
#topology = "mod_sim0.pdb"
#trajectory = "new_sim0.xtc"


# Shared per-process initialization
def init_worker():
    global u
    u = Universe(topology, trajectory)
    elements = [guess_atom_element(name) for name in u.atoms.names]
    u.add_TopologyAttr('elements', elements)

def process_bval1(b_val1):
    global u
    print(f"Worker PID {os.getpid()} processing b_val1 = {b_val1}")

    protein1 = u.select_atoms(f"prop tempfactor == {b_val1}")
    if len(protein1) == 0:
        print(f"b_val1 {b_val1} empty — skipping.")
        return

    n_frames = len(u.trajectory)
    df = pd.DataFrame(0.0, index=range(n_frames), columns=range(1, 1018))

    for ts in u.trajectory:
        frame = ts.frame
        pos1 = protein1.positions

        # Dynamically select nearby protein atoms
        nearby = u.select_atoms(
            "protein and around 30 group grp",
            grp=protein1
        )

        if len(nearby) == 0:
            continue

        bval2_labels = nearby.tempfactors.astype(int)
        unique_bval2 = np.unique(bval2_labels)
        dist_matrix = distance_array(pos1, nearby.positions, box=u.dimensions)

        for val in unique_bval2:
            mask = (bval2_labels == val)
            if np.any(mask):
                sub_dists = dist_matrix[:, mask]
                if np.min(sub_dists) < 5.0 :
                    df.loc[frame, val] = 1

    
    output_file = f"min_dists_frame{num}_{b_val1}.csv"
    df.to_csv(output_file)
    print(f"Saved: {output_file} (shape={df.shape})")

# Main block
if __name__ == "__main__":
    bval1_list = list(range(1010, 1018))
    with Pool(processes=min(cpu_count(), len(bval1_list)), initializer=init_worker) as pool:
        pool.map(process_bval1, bval1_list)

