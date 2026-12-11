#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov  4 09:56:44 2026

@author: saylorstrugar
"""
#READ_ME: Edit line 18 for your file and 33 for the names of phages you want to plot# 

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

# -------------------------------------------------------------
# Load data
# -------------------------------------------------------------
df = pd.read_csv(
    '/path_to_CSV.csv'
)

# Ensure PFU is numeric
df["PFU"] = pd.to_numeric(df["PFU"], errors="coerce")

# Drop rows with missing PFU
df = df.dropna(subset=["PFU"])

# -------------------------------------------------------------
# Define control and phage order
# -------------------------------------------------------------
control_strain = "10g"

# Desired phage plotting order
phages = ['WT T7', 'anti-AVA3', 'anti-Duf', 'anti-ppl', 'anti-TIR']

# All strains except control
test_strains = [s for s in df["Strain"].unique() if s != control_strain]

# Pseudocount
epsilon = 1.0

# -------------------------------------------------------------
# Loop through strains
# -------------------------------------------------------------
for strain in test_strains:

    ctrl = df[df["Strain"] == control_strain]
    test = df[df["Strain"] == strain]

    means = []
    errors = []
    plotted_phages = []

    for phage in phages:

        # Get PFU values
        ctrl_vals = ctrl.loc[ctrl["Phage"] == phage, "PFU"].values
        test_vals = test.loc[test["Phage"] == phage, "PFU"].values

        # -----------------------------------------------------
        # Skip if either dataset missing
        # -----------------------------------------------------
        if len(ctrl_vals) == 0 or len(test_vals) == 0:
            print(f"Skipping {phage} on {strain} (missing data)")
            continue

        # -----------------------------------------------------
        # Match replicate counts if unequal
        # -----------------------------------------------------
        n = min(len(ctrl_vals), len(test_vals))

        ctrl_vals = ctrl_vals[:n]
        test_vals = test_vals[:n]

        # -----------------------------------------------------
        # Compute EOP
        # -----------------------------------------------------
        EOP = (test_vals + epsilon) / (ctrl_vals + epsilon)

        # Log-space statistics
        logEOP = np.log10(EOP)

        mean_logEOP = np.mean(logEOP)
        std_logEOP = np.std(logEOP)

        mean_EOP = 10 ** mean_logEOP

        # Asymmetric log-scale error bars
        yerr_lower = mean_EOP - 10 ** (mean_logEOP - std_logEOP)
        yerr_upper = 10 ** (mean_logEOP + std_logEOP) - mean_EOP

        means.append(mean_EOP)
        errors.append([yerr_lower, yerr_upper])
        plotted_phages.append(phage)

    # ---------------------------------------------------------
    # Skip empty plots
    # ---------------------------------------------------------
    if len(plotted_phages) == 0:
        print(f"No valid phages for {strain}")
        continue

    # ---------------------------------------------------------
    # Plot
    # ---------------------------------------------------------
    plt.figure(figsize=(4, 5))

    x = np.arange(len(plotted_phages))

    # Convert errors
    yerr_array = np.array(errors).T

    plt.bar(
        x,
        means,
        yerr=yerr_array,
        capsize=5,
        color="steelblue"
    )

    # Log scale
    plt.yscale("log")
    plt.ylim(1e-6, 10)

    plt.yticks(
        [1, 0.1, 0.01, 0.001, 0.0001, 0.00001, 0.000001],
        [
            r'$10^0$',
            r'$10^{-1}$',
            r'$10^{-2}$',
            r'$10^{-3}$',
            r'$10^{-4}$',
            r'$10^{-5}$',
            r'$10^{-6}$'
        ]
    )

    plt.axhline(1, linestyle="--", color="black")

    plt.xticks(x, plotted_phages, rotation=45, ha="right")

    plt.ylabel("EOP")
    plt.title(strain)

    plt.tight_layout()
    plt.show()
