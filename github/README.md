# phage-defense-plots

Python scripts for plotting phage–defense system data: F-score heatmaps and volcano plots from screen results, plus OD growth curves and efficiency of plating (EOP) bar charts from plate and plate-reader assays.

Each script is standalone. Open it, set the path to your CSV, adjust any settings at the top, and run it. Figures are displayed with `plt.show()`.

## Requirements

- Python 3.8+
- pandas
- numpy
- matplotlib
- seaborn (Heatmap.py)
- scipy and statsmodels (imported in Volcano.py)

```bash
pip install pandas numpy matplotlib seaborn scipy statsmodels
```

## Scripts

| Script | What it makes | Input columns required |
|---|---|---|
| `Heatmap.py` | Heatmap of F-scores for the top variants across conditions | `Sequence_Name`, `<condition>_F`, `<condition>_q` |
| `Volcano.py` | One volcano plot per condition (ΔF-score vs. −log10 FDR) | `<condition>_F`, `<condition>_q` |
| `OD_curves.py` | Mean ± SD growth curves, one panel per strain | `immune_system`, `phage`, `time`, `raw_OD` |
| `EOP_plots.py` | EOP bar plots (log scale) per strain, relative to control | `Strain`, `Phage`, `PFU` |

Column names must match exactly. If your headers differ, edit the names in the script.

### Heatmap.py

Input is a CSV where the first 3 columns are identifiers and the data starts in column D. Data columns are paired per condition: `<condition>_F` (F-score) and `<condition>_q` (adjusted p-value / FDR).

How it works:

1. Keeps variants with `q < 0.05` in at least one condition.
2. For each condition, takes the top 10 variants by F-score.
3. Plots the union of those variants, with conditions on the y-axis and variants on the x-axis.
4. Moves the `10g` condition to the far right if present.

Adjustable settings are in the `USER SETTINGS` block at the top: color scale limits (`HEATMAP_MIN`, `HEATMAP_MAX`), figure size, and label font sizes.

### Volcano.py

Uses the same `_F` / `_q` column layout as the heatmap. The control (`control = "10g"`) is skipped, and a volcano plot is made for every other condition.

- Enriched: ΔF ≥ 2 and FDR ≤ 0.01 (red)
- Depleted: ΔF ≤ −2 and FDR ≤ 0.01 (blue)
- Everything else: not significant (grey)

Thresholds are `x_thresh` and `y_thresh` inside the loop.

### OD_curves.py

Groups rows by `immune_system`, `phage`, and `time`, then plots mean `raw_OD` with a shaded ±1 SD band across replicates. One subplot per strain, one line per phage. Rows with any missing values are dropped. The x-axis is limited to 0–10 (`plt.xlim`) and the figure size is set by `fig_width` and `fig_height`.

### EOP_plots.py

For each strain other than the control (`control_strain = "10g"`), computes EOP as `(test PFU + 1) / (control PFU + 1)` for each phage, then plots the mean on a log scale with asymmetric error bars (±1 SD computed in log10 space).

- Phages to plot, and their order, are set in the `phages` list.
- Replicates are matched by row order; if counts differ, the extras are dropped.
- Phages missing from either the control or test strain are skipped with a printed message.
- The y-axis is fixed at 10⁻⁶ to 10¹; edit `plt.ylim` and the tick labels if your data fall outside that range.

## Setup

1. Replace the placeholder path in `pd.read_csv(...)` in each script with the path to your CSV.
2. Check that your column names match the table above.
3. Run the script, for example `python Heatmap.py`.

The `READ_ME` comment at the top of each script gives line numbers for the path and settings. These may shift if you edit the file, so search for `read_csv` and `USER SETTINGS` instead.
