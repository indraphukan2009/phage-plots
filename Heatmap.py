#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov  4 10:13:24 2026

@author: saylorstrugar
"""
#READ_ME: edit line 33 with your path to the spreadsheet. Edit line 18-27 to adjust how the figure looks

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# ------------------------------------------------------------
# USER SETTINGS
# ------------------------------------------------------------

HEATMAP_MIN = -6
HEATMAP_MAX = 6

FIG_WIDTH =120
FIG_HEIGHT =40

X_LABEL_SIZE = 35
Y_LABEL_SIZE = 40
COLORBAR_TICK_SIZE = 30
COLORBAR_LABEL_SIZE = 30

# ------------------------------------------------------------
# Step 1: Load data
# ------------------------------------------------------------

df = pd.read_csv(
    '/Path_to_CSV.csv'
)

# ------------------------------------------------------------
# Step 2: Identify identifier columns and data columns
# ------------------------------------------------------------
# First 3 columns are identifiers
id_cols = df.columns[:3]

# Data starts in column D
data_cols = df.columns[3:]

# Identify F-score and SE columns
f_cols = [c for c in data_cols if c.endswith("_F")]
q_cols = [c for c in data_cols if c.endswith("_q")]

conditions = [c.replace("_F", "") for c in f_cols]

# ------------------------------------------------------------
# Step 3: Filter variants
# ------------------------------------------------------------

q_mask = (df[q_cols] < 0.05).any(axis=1)
filtered_for_selection = df[q_mask]

# ------------------------------------------------------------
# Step 4: Find top variants
# ------------------------------------------------------------

top_variants = set()

for cond in conditions:

    f_col = f"{cond}_F"

    top = (
        filtered_for_selection
        .sort_values(f_col, ascending=False)
        .head(10)["Sequence_Name"]
        .tolist()
    )

    top_variants.update(top)

# Preserve order
ordered_variants = list(top_variants)

# ------------------------------------------------------------
# Step 5: Build heatmap table
# ------------------------------------------------------------

# Set Internal_ID as index
heatmap_data = (
    df.set_index("Sequence_Name")[f_cols]
    .loc[ordered_variants]
    .rename(columns=lambda x: x.replace("_F", ""))
)

# ------------------------------------------------------------
# Optional: move "10g" to far right
# ------------------------------------------------------------

cols = list(heatmap_data.columns)

if "10g" in cols:
    cols = [c for c in cols if c != "10g"] + ["10g"]
    heatmap_data = heatmap_data[cols]

# ------------------------------------------------------------
# TRANSPOSE HEATMAP
# Conditions on Y-axis
# Variants on X-axis
# ------------------------------------------------------------

heatmap_data = heatmap_data.T

# ------------------------------------------------------------
# Step 6: Plot
# ------------------------------------------------------------

plt.figure(figsize=(FIG_WIDTH, FIG_HEIGHT))

ax = sns.heatmap(
    heatmap_data,
    cmap="coolwarm",
    vmin=HEATMAP_MIN,
    vmax=HEATMAP_MAX,
    annot=False,
    linewidths=0.5
)

# ------------------------------------------------------------
# Axis labels
# ------------------------------------------------------------

plt.xlabel("Sequence_Name", fontsize=22)
plt.ylabel("Condition", fontsize=22)

# ------------------------------------------------------------
# Tick label formatting
# ------------------------------------------------------------

# Variant labels on bottom at 45°
plt.xticks(
    rotation=45,
    ha="right",
    fontsize=X_LABEL_SIZE
)

# Conditions on left
plt.yticks(
    rotation=0,
    fontsize=Y_LABEL_SIZE
)

# ------------------------------------------------------------
# Colorbar formatting
# ------------------------------------------------------------

cbar = ax.collections[0].colorbar

# Tick label size
cbar.ax.tick_params(labelsize=COLORBAR_TICK_SIZE)

# Optional colorbar label
cbar.set_label(
    "F-score",
    fontsize=COLORBAR_LABEL_SIZE
)

# ------------------------------------------------------------
# Layout
# ------------------------------------------------------------

plt.tight_layout()
plt.show()
