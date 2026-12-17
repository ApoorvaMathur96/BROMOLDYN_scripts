import pandas as pd
import numpy as np
import os
import glob
import matplotlib.pyplot as plt
import seaborn as sns
files = ["g31_1_res-CF.csv", "g31_1_r2_res-CF.csv", "g31_1_r3_res-CF.csv",
          "g31_2_res-CF.csv", "g31_2_r2_res-CF.csv", "g31_2_r3_res-CF.csv", 
          "g31_3_res-CF.csv", "g31_3_r2_res-CF.csv", "g31_3_r3_res-CF.csv",
          "g52_1_res-CF.csv", "g52_1_r2_res-CF.csv", "g52_1_r3_res-CF.csv",
          "g52_2_res-CF.csv", "g52_2_r2_res-CF.csv", "g52_2_r3_res-CF.csv",
          "g52_3_res-CF.csv", "g52_3_r2_res-CF.csv", "g52_3_r3_res-CF.csv",
          "g100_res-CF.csv", "g100_r2_res-CF.csv", "g100_r3_res-CF.csv",
          "g200_res-CF.csv", "g200_r2_res-CF.csv", "g200_r3_res-CF.csv",
          "g300_res-CF.csv", "g300_r2_res-CF.csv", "g300_r3_res-CF.csv"]

labels = [ "GB3L_31_1_r1","GB3L_31_1_r2","GB3L_31_1_r3",
          "GB3L_31_2_r1","GB3L_31_2_r2","GB3L_31_2_r3",
          "GB3L_31_3_r1","GB3L_31_3_r2","GB3L_31_3_r3",
          "GB3L_52_1_r1","GB3L_52_1_r2","GB3L_52_1_r3",
          "GB3L_52_2_r1", "GB3L_52_2_r2","GB3L_52_2_r3",
          "GB3L_52_3_r1","GB3L_52_3_r2","GB3L_52_3_r3",
          "GB3L_BSA100_r1","GB3L_BSA100_r2","GB3L_BSA100_r3",
          "GB3L_BSA200_r1","GB3L_BSA200_r2","GB3L_BSA200_r3",
          "GB3L_BSA300_r1","GB3L_BSA300_r2","GB3L_BSA300_r3"]


          
          
          
dfs = []

for f in files:
    if not os.path.exists(f):
        print(f"Skipping {f}: file not found")
        continue
    df = pd.read_csv(f)
    df=df.iloc[:,1]
    #label = f.replace("_res-CF.csv", "")
    #df = df.add_prefix(label + "_")
    dfs.append(df)


combined = pd.concat(dfs, axis=1)
#combined = combined.clip(upper=1)
combined.columns = labels
#combined.to_csv("combined.csv")
fig,ax= plt.subplots(figsize=(14, 11))

ax = sns.heatmap(
    combined.T,
    annot=False,        # show numbers in cells
    fmt=".0f",         # integer formatting
    cmap="viridis",    # color scheme
    cbar=False
)
mappable = plt.cm.ScalarMappable(cmap="viridis")
#mappable.set_clim(0, vmax)


cbar = fig.colorbar(
    mappable,
    ax=ax,
    orientation="horizontal",
    location="bottom",
    fraction=0.02,
    pad=0.08,
    aspect=50,
)

cbar.set_label("Fraction of frames with contacts", fontsize=18, fontweight='bold')


cbar_ax = ax.figure.axes[-1]
for tick in cbar_ax.get_xticklabels():
    tick.set_fontsize(14)
    tick.set_fontweight('bold')  
      # tick label size
  
plt.ylabel("Crowded System", fontsize=18, fontweight="bold")

plt.xlabel("GB3L residue ID", fontsize=18, fontweight="bold")

# X-axis: residue IDs 1, 2, 3, ..., N
n_residues = combined.T.shape[1]

ax.set_xticks(np.arange(n_residues) + 0.5)

ax.set_xticklabels(
    np.arange(1, n_residues + 1)
)


ax.set_xticklabels(ax.get_xticklabels(), rotation=90, fontsize=14, fontweight='bold')
ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=14, fontweight='bold')

plt.tight_layout()
plt.savefig('contacts_heatmap_gb3l_new.png', dpi=600)
plt.show()
