import argparse

# --- Parse Command-Line Arguments ---
parser = argparse.ArgumentParser(description="Modify PDB file by assigning numeric chain identifiers.")
parser.add_argument("-in", "--input", required=True, help="Input PDB file name")
parser.add_argument("-out", "--output", required=True, help="Output PDB file name")
args = parser.parse_args()

# --- Process PDB File ---
with open(args.input, "r") as infile, open(args.output, "w") as outfile:
# Open input PDB file and create output file
    current_chain_number = 1  # Start with chain number 1

    for line in infile:
        if line.startswith("ATOM") or line.startswith("HETATM"):
            # Check if the current line's chain number is in the mapping
            chain_number = current_chain_number
            # Replace chain identifier with current_chain_id
            new_line = line[:60] +" "+ f"{current_chain_number:6.1f}" + f"\n"
            outfile.write(new_line)
        elif line.startswith("TER"):
            # Write the TER record
            outfile.write(line)
            # Move to the next chain number
            current_chain_number += 1

print("complete")
