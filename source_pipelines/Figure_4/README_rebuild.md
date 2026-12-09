# Figure 4: rebuild notes (clean folder)

## Flow
| Step | Script (`extract_scripts/`) | Output (in `data_rerun/`) |
|---|---|---|
| CNV, panel k matrix, h–j expression, minor cut | `rebuild_fig4_inputs.py` (new; replaces steps with no saved script) | `fig4_plot_data.h5`, `figure4_hij_expression.npz`, `singler_minor_predictions.csv.gz` |
| res0.5 UMAP bundle | `extract_figure4_cd_final.py` | `fig4_cd_final.h5` |
| minor reference markers | `export_full_minor_reference_markers.R` → `prepare_figure4_kl.py` | `figure4_kl_data.npz` (+ csv/json) |
| SingleR assets + overlays | `prepare_figure4_singler.py` (needs private crosswalk `FIG4_PATIENT_MAP`) | `singler/` (C, D, overlays.h5) |
| layout page a–j | `build_layout_page.py` + manual Ghostscript flatten | `Figure_4_layout_base.pdf` (kept as approved artwork) |
| final page | `../plot_figure4_one_page.py` (needs PyMuPDF) | `outputs*/Figure_4.{pdf,png,svg}` |

Rebuild checks done when the clean folder was set up: CNV score and status, the subtype matrix values, the h–j expression, the minor-label cut and the cell order all match the submitted files exactly.

## Environment for the final page
`02_plot.ipynb` runs on the `fig4_pymupdf` kernel (conda env `~/anaconda3/envs/fig4_pymupdf`: Python 3.9, matplotlib 3.9.2, PyMuPDF 1.24.14 from pip, the version pinned in the GH `environment.yml`). The extract steps use `bgnmf`. With this env the rendered `Figure_4.png` is byte-identical to `outputs/Figure_4.png`.