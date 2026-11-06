Part of Zenodo repo:
Structures and files for BROMOLDYN: A multiscale workflow to investigate protein dynamics and conformation in the cytoplasm


CONTENTS

The repository contains the following directories:

File/Directory                                  Description

1. BROMOLDYN_BD_sims.zip		All files for Brownian Dynamics simulations:

    1.1. Cytoplasm sims			All input structures and files used to simulate GFP/GB3L in 31 and 52 
					protein models of the bacterial cytoplasm for each replica as well the 
					final frame pdb file used to extract snapshots.
	1.1.1 GFP_31
	    1.1.1.1 Rep1
	    1.1.1.2 Rep2
	    1.1.1.3 Rep3
	1.1.2 GFP_52
	    1.1.2.1 Rep1
	    1.1.2.2 Rep2
	    1.1.2.3 Rep3
	1.1.3 GB3L_31
	    1.1.3.1 Rep1
	    1.1.3.2 Rep2
	    1.1.3.3 Rep3
	1.1.4 GB3L_52
	    1.1.4.1 Rep1
	    1.1.4.2 Rep2
	    1.1.4.3 Rep3
	1.1.5 grid


    1.2 BSA sims			All input structures and files used to simulate GFP/GB3L in 100, 200, 
					300 g/L BSA crowded systems for each replica

	1.2.1 BSA_100
	    1.2.1.1 Rep1
	    1.2.1.2 Rep2
	    1.2.1.3 Rep3
	1.2.2 BSA_200
	    1.2.2.1 Rep1
	    1.2.2.2 Rep2
	    1.2.2.3 Rep3
	1.2.3 BSA_300
	    1.2.3.1 Rep1
	    1.2.3.2 Rep2
	    1.2.3.3 Rep3
	1.2.4 grid_box


2. BROMOLDYN_MDsims.zip			All files for Molecular Dynamics simulations:

	2.1 Input files			Contains the .mdp files, .itp files and python scripts used for MD simulations the snapshots 

	2.2 MD Cytoplasm systems	Contains the starting pdb structures (snapshot from BD simulations of GFP
					 and GB3L in 31 and 52 protein models) for each MD simulation system.  

	2.3 MD BSA systems 		Contains the starting pdb structures for GFP and GB3L with 4 BSA molecules to simulate 100, 
					200 and 300 g/L crowded systems 
	
3. read_pdb.f90				The modified code from SDA7.3.3d, used to convert BD simulation frames to .pdb and .xtc files. 
					Change from original: line 199(!close(iusas) .
					To use: copy this file to src/ folder of SDA7.3.3d  

DESCRIPTION OF FILES 

The BROMOLDYN_BD_sims folder contains the following:

  > grid/ or  grid_box/ contains the precomputed potential energy grids for all proteins used in the BD simulation system. 
	
	-electrostatic potential (EP)
	inp: apbs.in, protein.pqr, out: protein.apbs.grd, protein.ep.grd (converted)
	-effective charges
	inp: ecm.in, protein_noH.pdb, protein.tcha, protein.ep.grd, out: protein.echa
	-electrostatic desolvation (ED)
	inp: ed.in, protein_noH.pdb, out: protein.ed.grd
	-hydrophobic desolvation (HD)
	inp: hd.in, protein_noH.pdb, out: protein.hd.grd
	-Lennard-Jones (repulsion) (LJ)
	inp: lj.in, protein_noH.pdb, out: protein.lj.grd
	-stokes volume:
	inp: tleap_prot.in, protein_noH.pdb, vol.in out: vol.out
	
   > genbox.in : input file for including all proteins in a simulation box
   > initial_pos : structure file as output from genbox tool ( before declashing, has overlaps)
   > start.bin : structure file without overlaps in protein structures (obtained after BD simulations with only LJ repulsions)
   > mod_last_frame.pdb : last frame of each BD simulation, after conversion into PDB and replacing B factor with chain number of each protein.

Scripts used for analysis:
1. write_chains.py: Rewrites pdb files with chain number (inplace of B factor) of each protein type ( If multiple chains were present in input, they are treated as a single entity) 
	inp: pdb file generated from the last frame of a BD simulation. out: modified pdb file. 

2. write_nearby_proteins.tcl : TCL script to be used in VMD to extract the protein around 20 Ang of each target protein molecule.
	inp: modified pdb file, out: prints the chain numbers found near the target protein and write th pdb files for each target protein and its microenvironment.

3. convert2xtc.py: converts the .dcd file obtained from conversion of BD trajectory to .xtc files
	inp: modified pdb file, BD trajectory DCD file, BD trajectory number out: BD xtc file. 
	** note: BD trajectories were split into several smaller ones of 800-1000 frames for efficient computation.

4. contacts_calculation.py : calculates the minimum pairwise distances between target protein and crowder proteins in each frame, and if distance is below 5 Ang, contact is recorded as present.   
	inp: modified pdb file, converted BD trajectory XTC file, chain numbers of the target protein and crowder proteins. out: chain-wise contact matrix for each target protein in each trajectory slice.
	

5. run_contacts.sh : Bash file to go through the steps for contact calculation, looping over the smaller BD trajectories.

6. total_contacts.py : Sums up all contact matrices obtained from contact_calculation after grouping chain numbers to its respective crowder protein type.
	inp: all contact matrices (min_contact*.csv) out: summed contacts matrix (total_contacts_gfp.csv)

7. heatmap.py: Plots the contacts of target-crowder proteins normalized by protein abundances over simulation time for all GFP/ GB3L BD simulations.
	inp : summed contact matrices for all BD simulations out: heatmap.png

8. avg_contacts.py: Plots the  total normalized contacts/ time for each protein type. 
	inp : summed contact matrices for all BD simulations out: avg_contacts.png 

9. md_parallel_contacts.py : calculates the minimum pairwise distances between target protein residues and crowder protein residues in each frame of MD simulations, and if distance is below 4 Ang, contact is recorded as present. 
	inp: pbc corrected trajectory XTC files, final frame pdb file, out: CSV of contacts for each frame.

10. total_contacts_md.py Sums up all residue wise contacts of the target proteins, and plots a heatmap of the contact frequency of target protein in each MD simulation snapshot.
	 inp : contact matrices for all MD simulations out: heatmap_md.png


