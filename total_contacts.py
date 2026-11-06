#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 16 16:39:18 2025
 
@author: apoorva
"""

import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import os
import csv

def generate_chain_mapping(ranges):
    """
    Generate a dictionary mapping chain numbers to identifiers based on specified ranges.
    Args:
    ranges (list of tuples): Each tuple contains (start, end, identifier).
    Returns:
    dict: Mapping of chain numbers to chain IDs.
    """
    chain_mapping = {}
    for start, end, identifier in ranges:
        for chain_number in range(start, end + 1):
            chain_mapping[chain_number] = identifier
    return chain_mapping

chain_assign=[ 
#chainnum	Protein name
(1, 213, 'MetE'),
(214,394, 'TufA/B'),
(395, 466,'CspC'),
(467, 521,'trna-Cys'),
(522, 576,'trna-Phe'),
(577, 619,'IcdA'),
(620, 645, 'Pgk'),
(646, 667, 'FusA'),
(668, 685, 'IlvC'),
(686, 703, 'Eno'),
(704, 718, 'GlyA'),
(719, 733, 'Crr'),
(734, 747, 'Adk'),
(748, 761, 'Efp'),
(762, 774, 'CysK'),
(775, 787, 'SodA'),
(788, 800, 'Mdh'),
(801, 812, 'Tsf'),
(813, 823, 'DnaK'),
(824, 834, 'Upp'),
(835, 845, 'SerC'),
(846, 855, 'HupA+B'),
(856, 865, 'GapA'),
(866, 875, 'PurL'),
(876, 884, 'Tig'),
(885, 893, 'SodB'),
(894, 902, 'Ppa'),
(903, 910, 'Bcp'),
(911, 917, 'AhpC'),
(918, 924, 'PurC'),
(925, 931, 'UspA'),
(932, 938, 'Hns'),
(939, 945, 'Frr'),
(946, 952, 'ProS'),
(953, 958, 'Fba'),
(959, 963, 'TpiA'),
(964, 968, 'AceE'),
(969, 972, 'GpmA'),
(973, 976, 'PurA'),
(977, 980, 'Asd'),
(981, 984, 'RpoABC'),
(985, 987, 'GltD'),
(988, 990, 'RpiA'),
(991, 993, 'PPiB'),
(994, 996, 'Pnp'),
(997, 1000, 'SucD+C'),
(1001, 1003, 'PyrB+I'),
(1004, 1005, 'PanB'),
(1006, 1007, 'DapA'),
(1008, 1008, 'MopA+B'),
(1009, 1009, 'GlnA'),
(1010, 1017, 'GFP')]

# Generate the chain mapping dictionary
chain_mapping = generate_chain_mapping(chain_assign)
protein_name=[item[2] for item in chain_assign]

combined_df = pd.DataFrame( columns=protein_name)
#loop to go to each GFP chain:
for i in range(1010,1018):
#loop through all frames for separate GFP chains
    gfp_chain_df= pd.DataFrame()
    for j in range(0,53):
        file_name = f"min_dists_frame{j}_{i}.csv" # Folder name
       
        try:  # Read the file, skipping comments
            df=pd.read_csv(file_name, index_col=0) 
            # append all except Time column
            gfp_chain_df = gfp_chain_df.append(df, ignore_index=True)
        except FileNotFoundError:
            print(f"File not found: {fname}")
        except Exception as e:
            print(f"Error reading {fname}: {e}")
    #assign chains to protein type
    combined_chains_df = pd.DataFrame( columns=protein_name) 
    for k in range(0,1017):
        assign_protname = chain_mapping.get(k+1) # get protein type from generated dictionary
        combined_chains_df[assign_protname] += gfp_chain_df.iloc[:,k+1] # add all chains of same protein type to the same coloumn
    combined_chains_df.to_csv(f"contacts_gfp_{i}.csv", index=False)
    combined_df += combined_chains_df
    print (f"Saved for GFP {i}")
combined_df.to_csv(f"total_contacts_gfp.csv", index=False)        



