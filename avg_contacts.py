# -*- coding: utf-8 -*-
"""
Created on Thu Jul  2 23:12:27 2026

@author: lenovo
"""


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

import csv

folder_names=["nc31","nc52","gb31","gb52"]#



abun_data31 = pd.read_csv("C:/Users/lenovo/Documents/TUB/bd52/abundance_31.csv")
print(abun_data31.columns.tolist())
data31 = dict(zip(abun_data31["Protein name"] , abun_data31["31-protein model"] ))

abun_data52 = pd.read_csv("C:/Users/lenovo/Documents/TUB/bd52/abundance_52.csv")
data52 = dict(zip(abun_data52["Protein name"] , abun_data52["52-protein-model"] ))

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
            abundance_dict = data31
            print("this loop works")
        elif len(prot_names)==52:
            abundance_dict = data52
        
        prot_names = sorted(prot_names, key=lambda x: abundance_dict[x],reverse=True)
        # Move GB3L and GFP to the end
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
        

        max_value.append( normalized_combined_df.values.max())
        all_norm_df.append(normalized_combined_df)    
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


colors = ['navy', 'seagreen', 'darkorange', 'mediumvioletred']

labels = ["GFP_31","GFP_52","GB3L_31","GB3L_52"]


# ====================================
# Figure
# ====================================
fig = plt.figure(figsize=(14, 24), dpi=600)

# Add an empty row between subplot 2 and 3
outer = fig.add_gridspec(
    5, 1,
    height_ratios=[1, 1, 0.1, 1, 1],
    hspace=0.35
)

low_ylim = (0, 0.005)
high_ylim = (0.005, 0.03)

count = 0

# Positions of the four real subplots
row_positions = [0, 1, 3, 4]

for j, row in enumerate(row_positions):

    normalized_averages = []

    # Average three replicates
    for i in range(3):
        df = all_norm_df[count]
        normalized_averages.append(df.mean(axis=0))
        count += 1

    data3 = np.array(normalized_averages)
#    prot_names2 = all_norm_df[count-1].columns.tolist()

    mean_avg = data3.mean(axis=0)
    std_avg = data3.std(axis=0)

    # Broken y-axis for each subplot
    inner = outer[row].subgridspec(
        2, 1,
        height_ratios=[0.5, 2],
        hspace=0.05
    )

    ax_top = fig.add_subplot(inner[0])
    ax_bot = fig.add_subplot(inner[1], sharex=ax_top)

    # ==========================
    # Bar plots
    # ==========================
    for ax in (ax_top, ax_bot):

        ax.bar(
            range(len(prot[count-1])),
            mean_avg,
            yerr=std_avg,
            align='center',
            alpha=0.7,
            color=colors[j],
            ecolor='black',
            capsize=2
        )

        ax.tick_params(
            axis='y',
            labelsize=14,
            direction='out',
            length=8,
            width=1.5,
            bottom=True,
            left=True
        )

    # ==========================
    # Broken y limits
    # ==========================
    ax_bot.set_ylim(low_ylim)
    ax_top.set_ylim(high_ylim)

    # ==========================
    # Hide connecting spines
    # ==========================
    ax_top.spines['bottom'].set_visible(False)
    ax_bot.spines['top'].set_visible(False)

    ax_top.tick_params(labelbottom=False)

    ax_bot.axhline(
        low_ylim[1],
        linestyle='dotted',
        color='black',
        linewidth=0.5
    )

    # ==========================
    # Break marks
    # ==========================
    d = 0.005

    kwargs_top = dict(
        transform=ax_top.transAxes,
        color='k',
        clip_on=False,
        linewidth=1.5
    )

    kwargs_bot = dict(
        transform=ax_bot.transAxes,
        color='k',
        clip_on=False,
        linewidth=1.5
    )

    ax_top.plot((-d, d), (-d, d), **kwargs_top)
    ax_top.plot((1-d, 1+d), (-d, d), **kwargs_top)

    ax_bot.plot((-d, d), (1-d, 1+d), **kwargs_bot)
    ax_bot.plot((1-d, 1+d), (1-d, 1+d), **kwargs_bot)

    # ==========================
    # X ticks (unchanged)
    # ==========================
    ax_bot.set_xticks(range(len(prot[count-1])))

    ax_bot.set_xticklabels(
        prot[count-1],
        rotation=90,
        ha='center',
        fontsize=14,
        fontweight='bold'
    )

    ax_bot.tick_params(
        axis='x',
        direction='out',
        length=8,
        width=1.5,
        bottom=True,
        right=True
    )


# ====================================
# Shared axis labels
# ====================================

fig.supxlabel(
    "Protein crowder",
    fontsize=24,
    fontweight='bold',
    y=0.03
)

fig.supylabel(
    "Nc/Time(us)",
    fontsize=24,
    fontweight='bold',
    x=0.04
)


fig.align_labels()


plt.savefig(
    "C:/Users/lenovo/Documents/TUB/bd52/avg_interactions_all_corr.png",dpi=300,
    bbox_inches='tight'
)

plt.show()

