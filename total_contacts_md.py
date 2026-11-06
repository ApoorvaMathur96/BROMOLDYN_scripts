import pandas as pd
import numpy as np
import os
import glob
import matplotlib.pyplot as plt
import seaborn as sns
files = ["o31_1_res_res.csv", "o31_1_r2_res_res.csv", "o31_1_r3_res_res.csv",
          "o31_2_res_res.csv", "o31_2_r2_res_res.csv", "o31_2_r3_res_res.csv", 
          "o31_3_res_res.csv", "o31_3_r2_res_res.csv", "o31_3_r3_res_res.csv",
          "o52_1_res_res.csv", "o52_1_r2_res_res.csv", "o52_1_r3_res_res.csv",
          "o52_2_res_res.csv", "o52_2_r2_res_res.csv", "o52_2_r3_res_res.csv",
          "o52_3_res_res.csv", "o52_3_r2_res_res.csv", "o52_3_r3_res_res.csv",
          "o_bsa100_res_res.csv", "o_bsa100_r2_res_res.csv", "o_bsa100_r3_res_res.csv",
          "o_bsa200_res_res.csv", "o_bsa200_r2_res_res.csv", "o_bsa200_r3_res_res.csv",
          "o_bsa300_res_res.csv", "o_bsa300_r2_res_res.csv", "o_bsa300_r3_res_res.csv"]
'''
labels = [ "GFP_31_1_r1","GFP_31_1_r2","GFP_31_1_r3",
          "GFP_31_2_r1","GFP_31_2_r2","GFP_31_2_r3",
          "GFP_31_3_r1","GFP_31_3_r2","GFP_31_3_r3",
          "GFP_52_1_r1","GFP_52_1_r2","GFP_52_1_r3",
          "GFP_52_2_r1", "GFP_52_2_r2","GFP_52_2_r3",
          "GFP_52_3_r1","GFP_52_3_r2","GFP_52_3_r3",
          "GFP_BSA100_r1","GFP_BSA100_r2","GFP_BSA100_r3",
          "GFP_BSA200_r1","GFP_BSA200_r2","GFP_BSA200_r3",
          "GFP_BSA300_r1","GFP_BSA300_r2","GFP_BSA300_r3"]

'''
dfs = []

for f in files:
    if not os.path.exists(f):
        print(f"Skipping {f}: file not found")
        continue
    df = pd.read_csv(f, index_col=0)
    label = f.replace("_res_res.csv", "")
    df = df.add_prefix(label + "_")
    dfs.append(df)


combined = pd.concat(dfs, axis=1)
combined = combined.clip(upper=1)
#combined.columns = labels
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

plt.xlabel("GFP residue ID", fontsize=18, fontweight="bold")

# X-axis: residue IDs 1, 2, 3, ..., N
n_residues = combined.T.shape[1]

ax.set_xticks(np.arange(n_residues) + 0.5)

ax.set_xticklabels(
    np.arange(1, n_residues + 1)
)


ax.set_xticklabels(ax.get_xticklabels(), rotation=90, fontsize=14, fontweight='bold')
ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=14, fontweight='bold')

plt.tight_layout()
plt.savefig('contacts_heatmap_gfp.png', dpi=600)
plt.show()
