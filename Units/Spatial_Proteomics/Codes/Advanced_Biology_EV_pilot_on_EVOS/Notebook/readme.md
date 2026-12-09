# Running the isPLA analysis notebook

Open [`full_analysis_notebook.ipynb`](full_analysis_notebook.ipynb) to view the saved figures and tables. Viewing these outputs does not require the source data.

## Software and setup

To rerun the analysis, use a Python 3 kernel in Jupyter with NumPy, pandas, Matplotlib, seaborn, and AnnData installed. Pillow and tifffile are used for optional image or mask inputs in the tonsil low-signal analysis.

In the **Setup** cell, set `ANALYSIS_DIR` to your PIPEX analysis folder or a local copy with the directory layout used in the notebook. Run the setup cells and then the cells in the section you need, in order. The repository contains the notebook and its saved results. Rerunning the data-dependent sections requires the corresponding PIPEX exports.

## Inputs by section

| Section | Inputs |
| --- | --- |
| 1. Whole-section bladder cell composition | `cell_data.csv` in the EV5 section directories immediately under `ANALYSIS_DIR`. |
| 2–3. Regional isPLA and spot counts | `cell_data.csv` and `anndata.h5ad` for each of the three ROIs per tissue under `ispla_aluora/`. Section 3 uses the merged data from Section 2 or its `master_cells.csv` export. |
| 4. Tonsil technical controls | `cell_data.csv` and `anndata.h5ad` for three ROIs per condition under `tonsil_negative_controls/`. |
| 5. Low-signal regions | Separate `anndata.h5ad` exports for the selected bladder and full-isPLA tonsil regions. The setup in this section shows the crop path for tonsil. |
| 6. Serial-section repeatability | The default analysis uses the whole-section counts saved in the notebook. The optional matched-area analysis needs a `cell_data.csv` and `anndata.h5ad` for each matched region in all three sections. |

The default isPLA-positive definition is at least one assigned spot per cell. The cutoff analysis also reports results for thresholds of two, three, and four spots. The serial sections and control ROIs are technical observations.

On a rerun, tables and figures are saved to the output folders defined in the relevant section.
