import MDAnalysis as mda
from MDAnalysis.coordinates.XTC import XTCWriter
from tqdm import tqdm
import argparse

# --- Parse Command-Line Arguments ---
parser = argparse.ArgumentParser(description="Convert trajectory to XTC format.")
parser.add_argument("-top", "--topology", required=True, help="Modified Input topology file (e.g., .pdb, .psf)")
parser.add_argument("-traj", "--trajectory", required=True, help="Input trajectory file (e.g., .dcd)")
parser.add_argument("-out", "--output", required=True, help="Output XTC file name")
args = parser.parse_args()

# --- Load Universe ---
u = mda.Universe(args.topology, args.trajectory)

# --- Setup Writer ---
with XTCWriter(args.output, n_atoms=u.atoms.n_atoms) as writer:
    for ts in tqdm(u.trajectory):
        writer.write(u.atoms)

print(f"Done: Saved compressed trajectory to {args.output}")


