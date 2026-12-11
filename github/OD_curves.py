#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov  4 09:59:26 2026

@author: saylorstrugar
"""
#READ_ME: edit line 16 with your spreadsheet and check that column titles match names in this file

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Step 1: Load the CSV Data
# Assuming you have a CSV file with columns like: 'time', 'strain', 'phage', 'induction', 'replicate', 'growth'
data = pd.read_csv('/path_to_CSV.csv', header=0)

# Step 2: Remove rows with NaN values
data = data.dropna()

# Step 4: Aggregate the data to calculate mean and std across replicates
# Now we group by strain, phage, and time (no induction)
final_grouped = data.groupby(['immune_system', 'phage', 'time']).agg(
    mean_growth=('raw_OD', 'mean'),
    std_growth=('raw_OD', 'std')
).reset_index()

# Step 5: Set up the plot
strains = final_grouped['immune_system'].unique()
phages = final_grouped['phage'].unique()

# Set color palette and line styles
phage_colors = plt.cm.get_cmap('tab10', len(phages))  # Set a color palette for phages

# Set figsize to be more square-like (adjust width and height to suit the number of strains)
# For example, if you have 3 strains, a square-like figure could have a figsize like (8, 8)
fig_height = 24  # Adjust the height based on the number of strains
fig_width = 10 # You can adjust this if necessary
fig, axes = plt.subplots(len(strains), 1, figsize=(fig_width, fig_height), sharex=False, sharey=True)

# If only one strain, `axes` is not an array, so make sure it's iterable
if len(strains) == 1:
    axes = [axes]

# Loop through each strain
for i, strain in enumerate(strains):
    ax = axes[i]
    ax.set_title(f'Strain: {strain}')
    ax.set_xlabel('Time')
    ax.set_ylabel('Growth')
  
    # Loop through phages for each strain
    for j, phage in enumerate(phages):
        # Filter the data for the current strain and phage
        subset = final_grouped[(final_grouped['immune_system'] == strain) &
                               (final_grouped['phage'] == phage)]

        # Plot the mean growth
        ax.plot(subset['time'], subset['mean_growth'], label=f'Phage: {phage}',
                color=phage_colors(j))

        # Add the shaded region for standard deviation
        ax.fill_between(subset['time'], 
                        subset['mean_growth'] - subset['std_growth'], 
                        subset['mean_growth'] + subset['std_growth'], 
                        color= "grey", alpha=0.2)

   # In the loop where you create the plot, modify the legend:
    ax.legend(loc='upper right', fontsize=5, bbox_to_anchor=(1.0, 1.0))

plt.xlim(0, 10)
#plt.ylim(0,0.)
plt.legend(fontsize=8)
# Step 6: Adjust layout and show the plot
plt.tight_layout()
plt.show()
