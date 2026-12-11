#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov  4 10:15:49 2026

@author: saylorstrugar
"""
#READ_ME: edit line 17 with your path to the spreadsheet.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

control = "10g"
data= pd.read_csv("/Volumes/sraman4/General/Saylor/Phage_protein_project/F_scores_filtered_noDMD.csv")
# -------------------------------------------------------------------
# Storage for volcano results
# -------------------------------------------------------------------
results = []

# -------------------------------------------------------------------
# Get conditions
# -------------------------------------------------------------------
f_cols = [c for c in data.columns if c.endswith("_F")]
conditions = [c.replace("_F", "") for c in f_cols]
conditions = [c for c in conditions if c != control]

# -------------------------------------------------------------------
# Loop through conditions
# -------------------------------------------------------------------
for cond in conditions:

    # ---------------------------------------------------------------
    # Pull F and SE values
    # ---------------------------------------------------------------
    f_c = data[f"{cond}_F"]
    

    q_c = data[f"{cond}_q"]
   
  
  #-----------------------
    neg_log10q = -np.log10(q_c + 1e-300)

    # ---------------------------------------------------------------
    # Save results
    # ---------------------------------------------------------------
    temp_df = pd.DataFrame({
        "Sequence_Name": data.index,
        "condition": cond,
        "delta_F": f_c.values,
        "padj": q_c,
        "neg_log10_padj": neg_log10q
    })

    results.append(temp_df)

    # ===============================================================
    # VOLCANO PLOT
    # ===============================================================
    plt.figure(figsize=(7,5))

    # ---------------------------------------------------------------
    # Significance thresholds
    # ---------------------------------------------------------------
    x_thresh = 2
    y_thresh = -np.log10(0.01)

    # ---------------------------------------------------------------
    # Masks
    # ---------------------------------------------------------------
    enriched = (
        (f_c >= x_thresh) &
        (neg_log10q >= y_thresh)
    )

    depleted = (
        (f_c <= -x_thresh) &
        (neg_log10q >= y_thresh)
    )

    nonsig = ~(enriched | depleted)

    # ---------------------------------------------------------------
    # Scatter plots
    # ---------------------------------------------------------------
    plt.scatter(
        f_c[nonsig],
        neg_log10q[nonsig],
        s=10,
        color='lightgrey',
        alpha=0.6,
        label='Not significant'
    )

    plt.scatter(
        f_c[enriched],
        neg_log10q[enriched],
        s=10,
        color='red',
        alpha=1,
        label='Enriched'
    )

    plt.scatter(
        f_c[depleted],
        neg_log10q[depleted],
        s=10,
        color='blue',
        alpha=1,
        label='Depleted'
    )

    # ---------------------------------------------------------------
    # Threshold lines
    # ---------------------------------------------------------------
    plt.axhline(
        y_thresh,
        color='grey',
        lw=1,
        linestyle='--'
    )

    plt.axvline(
        x_thresh,
        color='grey',
        lw=1,
        linestyle='--'
    )

    plt.axvline(
        -x_thresh,
        color='grey',
        lw=1,
        linestyle='--'
    )

    # ---------------------------------------------------------------
    # Labels
    # ---------------------------------------------------------------
    plt.title(f"{cond}", fontsize=20)
    plt.xlabel("∆ F-score", fontsize= 16)
    plt.ylabel("-log10(FDR)", fontsize= 16)
    

    plt.tight_layout()
    plt.show()
