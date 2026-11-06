# -*- coding: utf-8 -*-
"""
Created on Thu Jun 25 13:32:24 2026

@author: lenovo
"""

import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap
import os
import csv

folder_names=["nc31","nc52"]#["gb31","gb52"]#


abun_data31 = pd.read_csv("C:/Users/lenovo/Documents/TUB/bd52/abundance_31.csv")
print(abun_data31.columns.tolist())
data31 = dict(zip(abun_data31["Protein name"] , abun_data31["31-protein model"] ))
#abun_data31["31-protein-model"] 
#data31.dropna(inplace=True)
abun_data52 = pd.read_csv("C:/Users/lenovo/Documents/TUB/bd52/abundance_52.csv")
data52 = dict(zip(abun_data52["Protein name"] , abun_data52["52-protein-model"] ))
#abun_data52["52-protein-model"] 
#data52.dropna(inplace=True)
max_value=[]



abundance_gfp=8
all_norm_df=[]
time_df=[]
prot=[]
for name in folder_names:
    for i in range(1,4):
        path="C:/Users/lenovo/Documents/TUB/bd52/"+name+"_"+str(i)+"/total_contacts_gfp_corr.csv"
        combined_df_rep = pd.read_csv(path)
        time_length = combined_df_rep.shape[0]
        prot_names = combined_df_rep.columns.tolist()
        
        if len(prot_names)==31:
            #combined_df_rep.insert(0,'MetE',combined_df_rep.pop('MetE'))
            #combined_df_rep.insert(29,'GlnA',combined_df_rep.pop('GlnA'))
            abundance_dict = data31
            print("this loop works")
        elif len(prot_names)==52:
            #combined_df_rep.insert(3,'tRNA-cys',combined_df_rep.pop('tRNA-cys'))
            #combined_df_rep.insert(4,'tRNA-phe',combined_df_rep.pop('tRNA-phe'))
            abundance_dict = data52
        
        prot_names = sorted(prot_names, key=lambda x: abundance_dict[x],reverse=True)
        # Move GB3L to the end
        if "GB3L" in prot_names:
            prot_names.remove("GB3L")
            prot_names.append("GB3L")
        if "GFP" in prot_names:
            prot_names.remove("GFP")
            prot_names.append("GFP")
        # Reorder dataframe
        combined_df_rep = combined_df_rep[prot_names]

        # Get abundance in exactly the same order as dataframe columns
        abundance = [abundance_dict[p] for p in prot_names]


        # Normalize
        normalized_combined_df = combined_df_rep.div(
            pd.Series(abundance, index=prot_names) * abundance_gfp,
            axis="columns"
            )
        
        '''
        normalized_combined_df=pd.DataFrame(0.0, index=range(time_length), columns=prot_names)

        for j in range(len(prot_names)):
            col=prot_names[j]
            df = combined_df_rep[col]
            normalized_combined_df[col]= df /  (abundance[j]*abundance_gfp)
        '''
        max_value.append( normalized_combined_df.values.max())
        all_norm_df.append(normalized_combined_df.T)    
        time_df.append( time_length)
        prot.append(prot_names)
        replacements = {
            "TufA": "TufA/B",
            "PgK": "Pgk",
            "HupAB": "HupA/B",
            "HupA+B": "HupA/B",
            "PPiB": "PpiB",
            "PyrB+I": "PyrB/I",
            "SucD+C": "SucD/C",
            "MopA+B": "MopA/B",
        }
        
        for i in range(len(prot)):
            prot[i] = [replacements.get(p, p) for p in prot[i]]
            
            
vmax=0.14
cmap = LinearSegmentedColormap.from_list(
    "white_to_navy_strong_low",
    [
     "white","navy","red"
    ]
)

       
fig, axes = plt.subplots(2,3,figsize=(14, 22),gridspec_kw={'height_ratios': [1.1, 1.9]})
fig.subplots_adjust(hspace=0.1,wspace=0.05)  
axes = axes.flatten()

for i, ax in enumerate(axes):
          
    sns.heatmap( all_norm_df[i] ,
                vmax=vmax, 
                cmap =cmap,
                cbar=False,
                ax=ax,
                yticklabels=False)
    # Border around each heatmap
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(1.5)   # or 2
        spine.set_edgecolor("black")
    #ax.set_title('Contacts Over Time', fontsize=16, fontweight='bold')
    #ax.set_ylabel('Crowder Proteins', fontsize=20, fontweight='bold')
    ax.set_xlabel('Time (μs)', fontsize=18,fontweight='bold')
    if i==0 or i==3:
    # Ensu_re all y-ticks (proteins) are shown
        ax.set_ylabel('Protein Crowders', fontsize=20,fontweight='bold')
        ax.set_yticks(np.arange(len(prot[i])) + 0.5)
        ax.set_yticklabels(prot[i], fontsize=14, rotation=0,fontweight='bold')

    # Set x-tick labels
    xtick_positions = np.arange(0, 50001, 10000)
    xtick_labels = ["" if i == 0 else str(int(round(i / 10000, 1)))
                for i in xtick_positions]
    ax.set_xlim(0,50000)
    ax.set_xticks(xtick_positions)
    ax.set_xticklabels(xtick_labels, fontsize=14, fontweight='bold', rotation=0)


mappable = plt.cm.ScalarMappable(cmap=cmap)
mappable.set_clim(0, vmax)

cbar = fig.colorbar(
    mappable,
    ax=axes,
    orientation="horizontal",
    location="bottom",
    fraction=0.02,
    pad=0.05,
    aspect=50,
)

cbar.set_label("Nc", fontsize=18, fontweight='bold')


cbar_ax = ax.figure.axes[-1]

# make the tick labels bold and larger
for tick in cbar_ax.get_xticklabels():
    tick.set_fontsize(14)
    tick.set_fontweight('bold')        # tick label size
  


# Save the figure
plt.savefig("C:/Users/lenovo/Documents/TUB/bd52/heatmap_GFP_corr.png",dpi=600,bbox_inches='tight')
#print("Heatmap saved")
plt.show()

